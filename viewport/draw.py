"""Small GPU painter. All methods require Blender's main graphics context."""
from contextlib import contextmanager
import blf
import gpu
from gpu_extras.batch import batch_for_shader
from .ui import Rect
from .ground import DEPTH, RADIUS, SQUASH

DISPLAY_RGB_GLSL = '''
vec3 display_rgb(vec3 c) {
    c=max(c,vec3(0.0));
    return mix(12.92*c,1.055*pow(c,vec3(1.0/2.4))-0.055,step(vec3(0.0031308),c));
}
'''


def exit_button_shader():
    """Draw a round button and two rounded strokes in a single pass."""
    info = gpu.types.GPUShaderCreateInfo()
    info.vertex_in(0, 'VEC2', 'pos')
    info.push_constant('VEC4', 'bounds')
    info.push_constant('VEC4', 'background')
    info.push_constant('VEC4', 'clip_rect')
    interface = gpu.types.GPUStageInterfaceInfo('blosm_exit_button')
    interface.smooth('VEC2', 'local_pos')
    info.vertex_out(interface)
    info.fragment_out(0, 'VEC4', 'fragColor')
    info.vertex_source('''
    void main() {
        local_pos = 2.0 * pos - 1.0;
        gl_Position = vec4(2.0 * (bounds.xy + pos * bounds.zw) - 1.0, 0.0, 1.0);
    }''')
    info.fragment_source('''
    void main() {
        if (any(lessThan(gl_FragCoord.xy, clip_rect.xy)) ||
            any(greaterThanEqual(gl_FragCoord.xy, clip_rect.zw))) discard;
        // Reflect both diagonals into one segment in the positive quadrant.
        vec2 p = abs(local_pos);
        float stroke = length(p - vec2(min(0.36, 0.5 * (p.x + p.y))));
        float aa = 0.55 * fwidth(local_pos.x);
        float white = 1.0 - smoothstep(0.065-aa, 0.065+aa, stroke);
        float disc = 1.0 - smoothstep(1.0-2.0*aa, 1.0, length(p));
        fragColor = mix(background, vec4(1.0), white);
        fragColor.a *= disc;
    }''')
    return gpu.shader.create_from_info(info)


def ground_arrow_shader():
    """Project a unit disc and its chevron onto a small virtual ground plane."""
    info = gpu.types.GPUShaderCreateInfo()
    info.vertex_in(0, 'VEC2', 'pos')
    info.push_constant('VEC2', 'region_size')
    info.push_constant('VEC4', 'pad')
    info.push_constant('VEC4', 'step_data')
    info.push_constant('VEC4', 'clip_rect')
    info.push_constant('FLOAT', 'highlight')
    interface = gpu.types.GPUStageInterfaceInfo('blosm_ground_arrow')
    interface.smooth('VEC2', 'local_pos')
    info.vertex_out(interface)
    info.fragment_out(0, 'VEC4', 'fragColor')
    info.vertex_source('''
    void main() {
        local_pos = 2.0 * pos - 1.0;
        vec2 ground = step_data.xy + step_data.z * local_pos;
        float w = 1.0 + step_data.w * ground.y;
        vec2 screen = pad.xy * w + pad.zw * ground;
        gl_Position = vec4(2.0 * screen / region_size - vec2(w), 0.0, w);
    }''')
    info.fragment_source('''
    float chevron(vec2 p) {
        vec2 dir = step_data.xy;
        vec2 q = vec2(abs(dot(p, vec2(dir.y, -dir.x))), dot(p, dir) - 0.31);
        vec2 arm = vec2(0.65, -0.60);
        return length(q - arm * clamp(dot(q, arm) / dot(arm, arm), 0.0, 1.0)) - 0.115;
    }
    void main() {
        if (any(lessThan(gl_FragCoord.xy, clip_rect.xy)) ||
            any(greaterThanEqual(gl_FragCoord.xy, clip_rect.zw))) discard;
        float d = chevron(local_pos);
        float aa = max(0.001, 0.6 * fwidth(d));
        float white = 1.0 - smoothstep(-aa, aa, d);
        float shadow = 0.85 * (1.0 - smoothstep(-0.06, 0.15,
                                            chevron(local_pos + vec2(0.0, 0.105))));
        float radius = length(local_pos);
        float halo = highlight * (1.0 - smoothstep(1.0-fwidth(radius), 1.0, radius));
        // Composite the three layers locally, then supply straight alpha.
        float blue = halo * (1.0 - shadow) * (1.0 - white);
        float alpha = white + shadow * (1.0 - white) + blue;
        vec3 rgb = vec3(white) + blue * vec3(0.0, 0.72, 0.98);
        if (alpha < 0.001) discard;
        fragColor = vec4(rgb / alpha, alpha);
    }''')
    return gpu.shader.create_from_info(info)


class Painter:
    def __init__(self):
        self.shader = gpu.shader.from_builtin('UNIFORM_COLOR')
        self.batch = batch_for_shader(self.shader,'TRI_FAN',{'pos':((0,0),(1,0),(1,1),(0,1))})
        # Unit chevrons, independent of OS font coverage and UI scale.
        self.arrows = {}
        points = ((-1,-.38), (0,.65), (1,-.38), (.73,-.65), (0,.1), (-.73,-.65))
        for direction in ('up','right','down','left'):
            self.arrows[direction] = batch_for_shader(self.shader, 'TRIS', {'pos':points},
                indices=((0,1,4),(0,4,5),(1,2,3),(1,3,4)))
            points = tuple((y,-x) for x,y in points)
        self.frame = None
        self.clip_rect = None
        self.ground_shader = self.exit_shader = None
        info=gpu.types.GPUShaderCreateInfo()
        info.vertex_in(0,'VEC2','pos')
        info.push_constant('VEC4','bounds')
        info.push_constant('FLOAT','opacity')
        info.push_constant('INT','premultiplied')
        info.push_constant('VEC4','clip_rect')
        info.sampler(0,'FLOAT_2D','image_texture')
        interface=gpu.types.GPUStageInterfaceInfo('blosm_image_interface')
        interface.smooth('VEC2','uv')
        info.vertex_out(interface)
        info.fragment_out(0,'VEC4','fragColor')
        info.vertex_source('void main(){uv=pos;gl_Position=vec4((bounds.xy+pos*bounds.zw)*2.0-1.0,0.0,1.0);}')
        info.fragment_source(DISPLAY_RGB_GLSL+'''
        void main(){
            if(any(lessThan(gl_FragCoord.xy,clip_rect.xy)) || any(greaterThanEqual(gl_FragCoord.xy,clip_rect.zw))) discard;
            vec4 c=texture(image_texture,uv);
            if(premultiplied==1 && c.a>0.00001)c.rgb/=c.a;
            fragColor=vec4(display_rgb(c.rgb),c.a*opacity);}
        ''')
        self.image_shader=gpu.shader.create_from_info(info)
        self.image_batch=batch_for_shader(self.image_shader,'TRI_FAN',{'pos':((0,0),(1,0),(1,1),(0,1))})

    @contextmanager
    def state(self,frame):
        self.frame = frame
        blend,depth,mask = gpu.state.blend_get(),gpu.state.depth_test_get(),gpu.state.depth_mask_get()
        self.clip_rect=frame.region
        try:
            gpu.state.blend_set('ALPHA')
            gpu.state.depth_test_set('NONE')
            gpu.state.depth_mask_set(False)
            with self.clip(frame.available): yield self
        finally:
            gpu.state.depth_mask_set(mask)
            gpu.state.depth_test_set(depth)
            gpu.state.blend_set(blend)

    @contextmanager
    def clip(self,rect):
        # Blender exposes no scissor-enable getter. Clip geometry/shader pixels
        # instead of changing an enable bit that cannot safely be restored.
        old=self.clip_rect
        left,bottom=max(old.x,rect.x),max(old.y,rect.y)
        right,top=min(old.x+old.width,rect.x+rect.width),min(old.y+old.height,rect.y+rect.height)
        self.clip_rect=Rect(left,bottom,max(0,right-left),max(0,top-bottom))
        try: yield
        finally:self.clip_rect=old

    def pixel_clip(self):
        x,y,_,_=gpu.state.viewport_get()
        r,s=self.clip_rect,self.frame.scale
        return (x+r.x*s,y+r.y*s,x+(r.x+r.width)*s,y+(r.y+r.height)*s)

    def rect(self,rect,color):
        s = self.frame.scale
        r=self.clip_rect
        left,bottom=max(r.x,rect.x),max(r.y,rect.y)
        right,top=min(r.x+r.width,rect.x+rect.width),min(r.y+r.height,rect.y+rect.height)
        rect=Rect(left,bottom,max(0,right-left),max(0,top-bottom))
        with gpu.matrix.push_pop():
            gpu.matrix.translate((rect.x*s,rect.y*s,0))
            gpu.matrix.scale((rect.width*s,rect.height*s,1))
            self.shader.bind()
            self.shader.uniform_float('color',color)
            self.batch.draw(self.shader)

    def arrow(self,rect,direction,color):
        scale = self.frame.scale
        x,y = rect.x+rect.width/2,rect.y+rect.height/2
        radius = min(rect.width,rect.height)*.25
        if not (self.clip_rect.contains(x-radius,y-radius) and self.clip_rect.contains(x+radius,y+radius)):
            return
        with gpu.matrix.push_pop():
            gpu.matrix.translate((x*scale,y*scale,0))
            gpu.matrix.scale((radius*scale,radius*scale,1))
            self.shader.bind()
            self.shader.uniform_float('color',color)
            self.arrows[direction].draw(self.shader)

    def prepare_browse_controls(self):
        if self.ground_shader is None:
            self.ground_shader = ground_arrow_shader()
        if self.exit_shader is None:
            self.exit_shader = exit_button_shader()

    def exit_button(self, rect, hovered):
        shader = self.exit_shader
        region = self.frame.region
        shader.bind()
        shader.uniform_float('bounds', (rect.x/region.width, rect.y/region.height,
                                        rect.width/region.width, rect.height/region.height))
        shader.uniform_float('background', (.10,.40,.66,.92) if hovered else (.055,.07,.095,.78))
        shader.uniform_float('clip_rect', self.pixel_clip())
        self.batch.draw(shader)

    def ground_arrow(self, pad, direction, active):
        shader = self.ground_shader
        region = self.frame.region
        shader.bind()
        shader.uniform_float('region_size', (region.width, region.height))
        shader.uniform_float('pad', (pad.x, pad.y, pad.scale, pad.scale*SQUASH))
        shader.uniform_float('step_data', (*direction, RADIUS, DEPTH))
        shader.uniform_float('clip_rect', self.pixel_clip())
        shader.uniform_float('highlight', .43 if active else 0.)
        self.batch.draw(shader)

    def text(self,value,x,y,*,size=13,color=(.94,.96,1,1),max_width=None,center=False):
        s = self.frame.scale
        r=self.clip_rect
        if x<r.x or y<r.y+2 or y+size>r.y+r.height:return
        available=max(0,r.x+r.width-x)
        max_width=available if max_width is None else min(available,max_width)
        value = str(value).replace('\n',' ')
        blf.size(0,size*s)
        if max_width is not None:
            # Text fields are deliberately bounded (metadata may be long).
            value = value[:512]
            if blf.dimensions(0,value)[0] > max_width*s:
                while value and blf.dimensions(0,value+'…')[0] > max_width*s: value=value[:-1]
                value += '…' if value else ''
            if center:
                x += (max_width-blf.dimensions(0,value)[0]/s)/2
        blf.position(0,x*s,y*s,0)
        blf.color(0,*color)
        blf.draw(0,value)
        # Blender's font drawing can disable blending for subsequent widgets.
        gpu.state.blend_set('ALPHA')

    def image(self,reference,rect,*,fit='contain',opacity=1.):
        """Draw a borrowed ImageRef; preserve aspect unless stretch is explicit."""
        if fit not in {'contain','cover','stretch'}: raise ValueError('Unknown image fit')
        target=rect
        if fit!='stretch':
            width,height=reference.size
            ratio=(min if fit=='contain' else max)(rect.width/width,rect.height/height)
            target=Rect(rect.x+(rect.width-width*ratio)/2,rect.y+(rect.height-height*ratio)/2,width*ratio,height*ratio)
        region=self.frame.region
        with self.clip(rect):
            self.image_shader.bind()
            self.image_shader.uniform_float('bounds',(target.x/region.width,target.y/region.height,target.width/region.width,target.height/region.height))
            self.image_shader.uniform_float('opacity',opacity)
            self.image_shader.uniform_int('premultiplied',int(reference.premultiplied))
            self.image_shader.uniform_float('clip_rect',self.pixel_clip())
            self.image_shader.uniform_sampler('image_texture',reference.texture)
            self.image_batch.draw(self.image_shader)

    def release(self):
        self.arrows.clear()
        self.ground_shader = self.exit_shader = None
        self.batch = self.shader = None
        self.image_batch = self.image_shader = None
