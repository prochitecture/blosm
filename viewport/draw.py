"""Small GPU painter. All methods require Blender's main graphics context."""
from contextlib import contextmanager
import blf
import bpy
import gpu
from gpu_extras.batch import batch_for_shader
from .ui import Rect
from .theme import Theme
from .ground import DEPTH, RADIUS, SQUASH

DISPLAY_RGB_GLSL = '''
vec3 display_rgb(vec3 c) {
    c=max(c,vec3(0.0));
    return mix(12.92*c,1.055*pow(c,vec3(1.0/2.4))-0.055,step(vec3(0.0031308),c));
}
'''

# Theme colors and RGBA8 rasters are already sRGB. Custom POST_PIXEL shaders
# must supply linear RGB because the viewport encodes its output for display.
_LINEAR_RGB_GLSL = '''
vec3 linear_rgb(vec3 c) {
    c = clamp(c, 0.0, 1.0);
    return mix(c / 12.92, pow((c + 0.055) / 1.055, vec3(2.4)), step(vec3(0.04045), c));
}
'''


def _quad(name):
    """Unit quad shared by clipped widget backgrounds and vector icons."""
    info = gpu.types.GPUShaderCreateInfo()
    info.vertex_in(0, 'VEC2', 'pos')
    info.push_constant('VEC4', 'bounds')
    info.push_constant('VEC4', 'clip_rect')
    interface = gpu.types.GPUStageInterfaceInfo(name)
    interface.smooth('VEC2', 'uv')
    info.vertex_out(interface)
    info.fragment_out(0, 'VEC4', 'fragColor')
    info.vertex_source('''
    void main() {
        uv = pos;
        gl_Position = vec4(2.0 * (bounds.xy + pos * bounds.zw) - 1.0, 0.0, 1.0);
    }''')
    return info


def widget_shader():
    """Pixel-space rounded corners, border and optional slider fill in one pass."""
    info = _quad('blosm_widget')
    # Keep push constants within the Vulkan minimum of 128 bytes.
    for key in ('metrics', 'radii', 'background', 'outline', 'item_color'):
        info.push_constant('VEC4', key)
    info.push_constant('VEC2', 'shading')
    info.fragment_source(_LINEAR_RGB_GLSL + '''
    void main() {
        if (any(lessThan(gl_FragCoord.xy, clip_rect.xy)) ||
            any(greaterThanEqual(gl_FragCoord.xy, clip_rect.zw))) discard;
        vec2 half_size = metrics.xy * 0.5;
        vec2 p = (uv - 0.5) * metrics.xy;
        // Corner order: bottom left, bottom right, top right, top left.
        float radius = p.y < 0.0 ? (p.x < 0.0 ? radii.x : radii.y)
                                 : (p.x < 0.0 ? radii.w : radii.z);
        vec2 q = abs(p) - half_size + radius;
        float d = length(max(q, vec2(0.0))) + min(max(q.x, q.y), 0.0) - radius;
        float coverage = clamp(0.5 - d, 0.0, 1.0);
        float fill = clamp((metrics.w - uv.x) * metrics.x + 0.5, 0.0, 1.0);
        vec4 face = mix(background, item_color, fill);
        face.rgb += vec3(mix(shading.x, shading.y, uv.y));
        float stroke = metrics.z > 0.0 ? clamp(0.5 + d + metrics.z, 0.0, 1.0) : 0.0;
        fragColor = mix(face, outline, stroke);
        fragColor.rgb = linear_rgb(fragColor.rgb);
        fragColor.a *= coverage;
    }''')
    return gpu.shader.create_from_info(info)


_ICONS = {'CLOSE':0, 'EXTERNAL':1, 'LEFT':2, 'RIGHT':3, 'UP':4, 'DOWN':5, 'CHECK':6,
          'SEARCH':7, 'NEWS':8, 'LAYERS':9, 'MOVE':10}


def icon_shader():
    """Icons with rounded strokes, independent of OS font coverage."""
    info = _quad('blosm_icon')
    info.push_constant('VEC4', 'ink')
    info.push_constant('INT', 'symbol')
    info.fragment_source(_LINEAR_RGB_GLSL + '''
    float segment(vec2 p, vec2 a, vec2 b) {
        vec2 v = b - a;
        return length(p - a - v * clamp(dot(p - a, v) / dot(v, v), 0.0, 1.0));
    }
    void main() {
        if (any(lessThan(gl_FragCoord.xy, clip_rect.xy)) ||
            any(greaterThanEqual(gl_FragCoord.xy, clip_rect.zw))) discard;
        vec2 p = 2.0 * uv - 1.0;
        float d;
        if (symbol == 0) {
            d = segment(abs(p), vec2(0.0), vec2(0.55)) - 0.105;
        } else if (symbol == 1) {
            // Open square and northeast arrow. Reflect about the diagonal.
            vec2 q = vec2(min(p.x,p.y), max(p.x,p.y));
            d = min(segment(q, vec2(-0.74), vec2(-0.74,0.54)),
                    segment(q, vec2(-0.74,0.54), vec2(-0.20,0.54)));
            d = min(d, segment(q, vec2(0.12,0.74), vec2(0.74)));
            d = min(d, segment(q, vec2(-0.08), vec2(0.74))) - 0.082;
        } else if (symbol == 10) {
            // Reflect one half of an arrow across both axes and the diagonal.
            vec2 q = vec2(min(abs(p.x),abs(p.y)), max(abs(p.x),abs(p.y)));
            d = min(segment(q, vec2(0.), vec2(0.,.78)),
                    segment(q, vec2(0.,.78), vec2(.25,.53))) - .085;
        } else if (symbol == 9) {
            // A diamond above two exposed edges of the sheets below it.
            vec2 q = vec2(abs(p.x), p.y);
            d = segment(vec2(q.x,abs(q.y-.37)), vec2(0.,.39), vec2(.78,0.));
            d = min(d, segment(q, vec2(0.,-.38), vec2(.78,.01)));
            d = min(d, segment(q, vec2(0.,-.76), vec2(.78,-.37))) - .083;
        } else if (symbol == 8) {
            vec2 box = abs(p) - vec2(.76,.64);
            d = abs(max(box.x,box.y)) - .075;
            d = min(d, max(abs(p.x+.27)-.22,abs(p.y-.14)-.22));
            d = min(d, segment(p, vec2(-.49,-.34), vec2(.49,-.34))-.065);
            d = min(d, segment(p, vec2(.14,.28), vec2(.49,.28))-.065);
            d = min(d, segment(p, vec2(.14,.0), vec2(.49,.0))-.065);
        } else if (symbol == 7) {
            d = min(abs(length(p-vec2(-.18,.18))-.48),
                    segment(p, vec2(.15,-.15), vec2(.69,-.69))) - .085;
        } else if (symbol == 6) {
            d = min(segment(p, vec2(-0.59,0.02), vec2(-0.16,-0.43)),
                    segment(p, vec2(-0.16,-0.43), vec2(0.62,0.49))) - 0.12;
        } else {
            if (symbol < 4) p = p.yx;
            if (symbol == 2 || symbol == 5) p.y = -p.y;
            d = segment(vec2(abs(p.x), p.y), vec2(0.0,0.32), vec2(0.59,-0.27)) - 0.11;
        }
        fragColor = vec4(linear_rgb(ink.rgb), ink.a);
        fragColor.a *= clamp(0.5 - d / fwidth(p.x), 0.0, 1.0);
    }''')
    return gpu.shader.create_from_info(info)


_TURN_SYMBOLS = {'turn_left':-1, 'turn_right':1, 'turn_around':2}


def ground_arrow_shader():
    """Project a disc and its straight or curved arrow onto the ground plane."""
    info = gpu.types.GPUShaderCreateInfo()
    info.vertex_in(0, 'VEC2', 'pos')
    info.push_constant('VEC2', 'region_size')
    info.push_constant('VEC4', 'pad')
    info.push_constant('VEC4', 'step_data')
    info.push_constant('VEC4', 'clip_rect')
    info.push_constant('FLOAT', 'highlight')
    info.push_constant('FLOAT', 'alpha_scale')
    info.push_constant('INT', 'turn')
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
    float lineDistance(vec2 p, vec2 a, vec2 b) {
        vec2 v = b - a;
        return length(p - a - v * clamp(dot(p - a, v) / dot(v, v), 0.0, 1.0));
    }
    float arrowDistance(vec2 p) {
        if (turn == 2) {
            // Two stems joined by an upper semicircle. The head points back.
            vec2 q = vec2(abs(p.x), p.y - 0.15);
            float arc = abs(length(q) - 0.42);
            float stems = lineDistance(q, vec2(0.42,-0.65), vec2(0.42,0.0));
            float head = lineDistance(vec2(abs(p.x + 0.42),p.y),
                                      vec2(0.0,-0.55), vec2(0.33,-0.17));
            return min(head, q.y > 0.0 ? arc : stems) - 0.098;
        }
        if (turn != 0) {
            // Mirror one rounded quarter turn for the opposite side.
            p.x *= -float(turn);
            vec2 q = p - vec2(-0.10,-0.14);
            float stem = lineDistance(p, vec2(0.33,-0.61), vec2(0.33,-0.14));
            float shaft = lineDistance(p, vec2(-0.10,0.29), vec2(-0.66,0.29));
            float bend = q.x > 0.0 && q.y > 0.0 ? abs(length(q) - 0.43) : min(stem,shaft);
            float head = lineDistance(vec2(p.x,abs(p.y - 0.29)),
                                      vec2(-0.66,0.0), vec2(-0.28,0.39));
            return min(bend,head) - 0.105;
        }
        vec2 dir = step_data.xy;
        vec2 q = vec2(abs(dot(p, vec2(dir.y, -dir.x))), dot(p, dir) - 0.31);
        vec2 arm = vec2(0.65, -0.60);
        return length(q - arm * clamp(dot(q, arm) / dot(arm, arm), 0.0, 1.0)) - 0.115;
    }
    void main() {
        if (any(lessThan(gl_FragCoord.xy, clip_rect.xy)) ||
            any(greaterThanEqual(gl_FragCoord.xy, clip_rect.zw))) discard;
        float d = arrowDistance(local_pos);
        float aa = max(0.001, 0.6 * fwidth(d));
        float white = 1.0 - smoothstep(-aa, aa, d);
        float shadow = 0.85 * (1.0 - smoothstep(-0.06, 0.15,
                                            arrowDistance(local_pos + vec2(0.0, 0.105))));
        float radius = length(local_pos);
        float halo = highlight * (1.0 - smoothstep(1.0-fwidth(radius), 1.0, radius));
        // Composite the three layers locally, then supply straight alpha.
        float blue = halo * (1.0 - shadow) * (1.0 - white);
        float alpha = white + shadow * (1.0 - white) + blue;
        vec3 rgb = vec3(white) + blue * vec3(0.0, 0.72, 0.98);
        if (alpha < 0.001) discard;
        fragColor = vec4(rgb / alpha, alpha * alpha_scale);
    }''')
    return gpu.shader.create_from_info(info)


class Painter:
    def __init__(self):
        self._opacity = 1.
        self.shader = gpu.shader.from_builtin('UNIFORM_COLOR')
        self.batch = batch_for_shader(self.shader,'TRI_FAN',{'pos':((0,0),(1,0),(1,1),(0,1))})
        self.widget_shader = widget_shader()
        self.icon_shader = icon_shader()
        self.frame = None
        self.clip_rect = None
        self.ground_shader = None
        info=gpu.types.GPUShaderCreateInfo()
        info.vertex_in(0,'VEC2','pos')
        info.push_constant('VEC4','bounds')
        info.push_constant('FLOAT','opacity')
        info.push_constant('INT','image_mode')
        info.push_constant('VEC4','clip_rect')
        info.sampler(0,'FLOAT_2D','image_texture')
        interface=gpu.types.GPUStageInterfaceInfo('blosm_image_interface')
        interface.smooth('VEC2','uv')
        info.vertex_out(interface)
        info.fragment_out(0,'VEC4','fragColor')
        info.vertex_source('void main(){uv=pos;gl_Position=vec4((bounds.xy+pos*bounds.zw)*2.0-1.0,0.0,1.0);}')
        info.fragment_source(DISPLAY_RGB_GLSL + _LINEAR_RGB_GLSL + '''
        void main(){
            if(any(lessThan(gl_FragCoord.xy,clip_rect.xy)) || any(greaterThanEqual(gl_FragCoord.xy,clip_rect.zw))) discard;
            vec2 edge = 0.5/vec2(textureSize(image_texture,0));
            vec4 c=texture(image_texture,clamp(uv,edge,1.0-edge));
            if(image_mode==1 && c.a>0.00001)c.rgb/=c.a;
            fragColor=vec4(image_mode==2 ? linear_rgb(c.rgb) : display_rgb(c.rgb),c.a*opacity);}
        ''')
        self.image_shader=gpu.shader.create_from_info(info)
        self.image_batch=batch_for_shader(self.image_shader,'TRI_FAN',{'pos':((0,0),(1,0),(1,1),(0,1))})

    @contextmanager
    def state(self,frame):
        self.frame = frame
        self.theme = Theme(bpy.context.preferences)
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

    @contextmanager
    def fade(self, opacity):
        """Scale only the enclosed drawing operations, including text and icons."""
        previous = self._opacity
        self._opacity *= max(0., min(1., opacity))
        try:
            yield
        finally:
            self._opacity = previous

    def _color(self, color):
        return color if self._opacity == 1. else (*color[:3], color[3]*self._opacity)

    def pixel_clip(self):
        x,y,_,_=gpu.state.viewport_get()
        r,s=self.clip_rect,self.frame.scale
        return (x+r.x*s,y+r.y*s,x+(r.x+r.width)*s,y+(r.y+r.height)*s)

    def backdrop(self, color, rect=None):
        """Paint a background under overlapping Blender regions, without moving controls."""
        old = self.clip_rect
        try:
            self.clip_rect = self.frame.region
            self.rect(rect if rect is not None else self.frame.region, color)
        finally:
            self.clip_rect = old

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
            self.shader.uniform_float('color',self._color(color))
            self.batch.draw(self.shader)

    def _bind_quad(self, shader, rect):
        # Snap shared edges once in device pixels. Adjacent controls meet
        # without seams at fractional scales, even after a sidebar resize.
        s = self.frame.scale
        region = self.frame.region
        x, y = round(rect.x*s), round(rect.y*s)
        w, h = round((rect.x+rect.width)*s)-x, round((rect.y+rect.height)*s)-y
        shader.bind()
        shader.uniform_float('bounds', (x/(region.width*s), y/(region.height*s),
                                        w/(region.width*s), h/(region.height*s)))
        shader.uniform_float('clip_rect', self.pixel_clip())
        return w, h

    def rounded_rect(self, rect, color, radius, *, outline=None, corners=(1,1,1,1),
                     fill=None, fraction=0., shading=(0.,0.)):
        """Radius is in logical pixels. Corner flags start at bottom left and run CCW."""
        if rect.width <= 0 or rect.height <= 0:
            return
        shader = self.widget_shader
        w, h = self._bind_quad(shader, rect)
        s = self.frame.scale
        radius = max(0., min(radius*s, w/2, h/2))
        border = max(1, round(.7*s)) if outline is not None else 0
        shader.uniform_float('metrics', (w, h, border, max(0., min(1., fraction))))
        shader.uniform_float('radii', tuple(radius if corner else 0. for corner in corners))
        shader.uniform_float('background', self._color(color))
        shader.uniform_float('outline', self._color(outline or color))
        shader.uniform_float('item_color', self._color(fill or color))
        shader.uniform_float('shading', shading)
        self.batch.draw(shader)

    def icon(self, rect, name, color):
        shader = self.icon_shader
        self._bind_quad(shader, rect)
        shader.uniform_float('ink', self._color(color))
        shader.uniform_int('symbol', _ICONS[name])
        self.batch.draw(shader)

    def arrow(self, rect, direction, color):
        size = min(rect.width, rect.height)*.67
        self.icon(Rect(rect.x+(rect.width-size)/2, rect.y+(rect.height-size)/2, size, size),
                  direction.upper(), color)

    def panel(self, rect, *, tooltip=False, corners=(1,1,1,1)):
        style = self.theme.tooltip if tooltip else self.theme.panel
        self.rounded_rect(rect, style.background, min(style.radius(rect), 7.),
                          outline=style.outline, corners=corners, shading=style.shading)

    def tooltip(self, rect, text):
        self.panel(rect, tooltip=True)
        self.label(rect, text, color=self.theme.tooltip.text, small=True)

    def button(self, rect, label, state='NORMAL', *, icon=None, corners=(1,1,1,1), circle=False, primary=False):
        style = (self.theme.primary if primary else self.theme.button)[state]
        radius = min(rect.width, rect.height)/2 if circle else style.radius(rect)
        self.rounded_rect(rect, style.background, radius, outline=style.outline,
                          corners=corners, shading=style.shading)
        self.label(rect, label, color=style.text, icon=icon)

    def link(self, rect, label, state, size):
        """Small underlined text on the existing panel, with native hover feedback."""
        style = self.theme.panel
        if state in {'HOVER', 'PRESSED'}:
            style = self.theme.button[state]
            self.rounded_rect(rect, style.background, style.radius(rect))
        scale = self.frame.scale
        width = min(rect.width-12, self.measure(label, scale, size))
        if width <= 0:
            return
        x = rect.x + (rect.width-width)/2
        y = rect.y + (rect.height-blf.dimensions(0, 'H')[1]/scale)/2
        self.text(label, x, y, size=size, color=style.text, max_width=rect.width-12)
        self.rect(Rect(x, y-3, width, 1/scale), style.text)

    def checkbox(self, rect, label, checked, state='NORMAL'):
        self.panel(rect)
        box = Rect(rect.x+7, rect.y+(rect.height-16)/2, 16, 16)
        style = self.theme.button['PRESSED' if checked else state]
        self.rounded_rect(box, style.background, 4, outline=style.outline)
        if checked:
            self.icon(box, 'CHECK', style.text)
        self.label(Rect(rect.x+23, rect.y, rect.width-23, rect.height), label, center=False)

    def slider(self, rect, label, value, state='NORMAL'):
        style = self.theme.slider[state]
        value = max(0., min(1., value))
        self.rounded_rect(rect, style.background, style.radius(rect), outline=style.outline,
                          fill=style.item, fraction=value, shading=style.shading)
        self.label(rect, f'{label}  {value:.0%}', color=style.text)

    def prepare_browse_controls(self):
        if self.ground_shader is None:
            self.ground_shader = ground_arrow_shader()

    def ground_arrow(self, pad, direction, active, action=None):
        shader = self.ground_shader
        region = self.frame.region
        shader.bind()
        shader.uniform_float('region_size', (region.width, region.height))
        shader.uniform_float('pad', (pad.x, pad.y, pad.scale, pad.scale*SQUASH))
        shader.uniform_float('step_data', (*direction, RADIUS, DEPTH))
        shader.uniform_float('clip_rect', self.pixel_clip())
        shader.uniform_float('highlight', .43 if active else 0.)
        shader.uniform_float('alpha_scale', self._opacity)
        shader.uniform_int('turn', _TURN_SYMBOLS.get(action, 0))
        self.batch.draw(shader)

    def label(self, rect, value, *, color=None, icon=None, small=False, center=True):
        """Vertically center a bounded caption with an optional leading icon."""
        if rect.width <= 0 or rect.height <= 0:
            return
        color = color or self.theme.panel.text
        s = self.frame.scale
        size = min(self.theme.font_size - int(small), max(1., rect.height-5))
        cy = rect.y+rect.height/2
        if icon and not value:
            side = min(rect.width*.6, rect.height*.6, size*1.5)
            self.icon(Rect(rect.x+(rect.width-side)/2, cy-side/2, side, side), icon, color)
            return
        blf.size(0, size*s)
        inset = 6.
        width = rect.width - 2*inset
        if icon:
            side = min(size+3, rect.height)
            group = side+6+blf.dimensions(0, str(value)[:512])[0]/s
            # Keep the text (especially source attribution) in compact layouts.
            if group <= width:
                if center:
                    inset += (width-group)/2
                self.icon(Rect(rect.x+inset, cy-side/2, side, side), icon, color)
                inset += side+6
                center = False
                width = rect.width-inset-6
        baseline = cy - blf.dimensions(0, 'H')[1]/(2*s)
        self.text(value, rect.x+inset, baseline, size=size, color=color,
                  max_width=width, center=center)

    @staticmethod
    def measure(value, scale, size=12):
        blf.size(0, size*scale)
        return blf.dimensions(0, value)[0]/scale

    def text(self,value,x,y,*,size=13,color=None,max_width=None,center=False):
        s = self.frame.scale
        r=self.clip_rect
        if x<r.x or y<r.y+2 or y+size>r.y+r.height:return
        available=max(0,r.x+r.width-x)
        max_width=available if max_width is None else min(available,max_width)
        value = str(value).replace('\n',' ')
        blf.size(0,size*s)
        # Bound work for long contributor names and status messages.
        value = value[:512]
        if blf.dimensions(0,value)[0] > max_width*s:
            low, high = 0, len(value)
            while low+1 < high:
                mid = (low+high)//2
                if blf.dimensions(0,value[:mid]+'…')[0] <= max_width*s:
                    low = mid
                else:
                    high = mid
            if not low:
                return
            value = value[:low]+'…'
        if center:
            x += (max_width-blf.dimensions(0,value)[0]/s)/2
        blf.position(0,round(x*s),round(y*s),0)
        blf.color(0,*self._color(color or self.theme.panel.text))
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
            self.image_shader.uniform_float('opacity',opacity*self._opacity)
            # Borrowed Blender images use straight (0) or premultiplied (1)
            # alpha. Raster (2) holds the original, display-encoded bytes.
            mode = 2 if getattr(reference,'display_rgb',False) else int(reference.premultiplied)
            self.image_shader.uniform_int('image_mode',mode)
            self.image_shader.uniform_float('clip_rect',self.pixel_clip())
            self.image_shader.uniform_sampler('image_texture',reference.texture)
            self.image_batch.draw(self.image_shader)

    def release(self):
        self.ground_shader = self.icon_shader = self.widget_shader = None
        self.batch = self.shader = None
        self.image_batch = self.image_shader = None
