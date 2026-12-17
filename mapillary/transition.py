"""Two-photo navigation. No scene objects, render changes or per-frame downloads."""
from array import array
import math

import gpu
from gpu_extras.batch import batch_for_shader
from mathutils import Matrix, Vector

from ..viewport.draw import DISPLAY_RGB_GLSL
from ..viewport.transition import Transition, perspective
from .perspective import horizontal_focal


SEPARATE_ZOOM_RATIO = 1.25


# Both the stationary and moving viewer must use the same spherical mapping,
# including oriented panoramas, longitude wrap and pole filtering.
PANORAMA_GLSL = '''
vec4 spherical_photo(sampler2D photo_texture, vec3 local, int orientation) {
    vec3 d=normalize(vec3(local.x,-local.y,-local.z));
    if(orientation==3) d.xy=-d.xy;
    else if(orientation==6) d.xy=vec2(d.y,-d.x);
    else if(orientation==8) d.xy=vec2(-d.y,d.x);
    float u=fract(0.5+atan(d.x,d.z)/6.28318530718);
    float v=0.5+atan(d.y,length(d.xz))/3.14159265359;
    vec2 uv=vec2(u,v);
    if(orientation==3) uv=1.0-uv;
    else if(orientation==6) uv=vec2(1.0-v,u);
    else if(orientation==8) uv=vec2(v,1.0-u);
    uv.y=1.0-uv.y;
    // Pole clamp prevents filtering the opposite pole. Wrap only longitude.
    vec2 half_texel=0.5/vec2(textureSize(photo_texture,0));
    if(orientation==6 || orientation==8) uv.x=clamp(uv.x,half_texel.x,1.0-half_texel.x);
    else uv.y=clamp(uv.y,half_texel.y,1.0-half_texel.y);
    // Explicit longitude wrap works with Blender-owned sampler settings,
    // including at the seam where a clamped sampler alone would leave a line.
    bool portrait=orientation==6 || orientation==8;
    float n=float(portrait?textureSize(photo_texture,0).y:textureSize(photo_texture,0).x);
    float pixel=(portrait?uv.y:uv.x)*n-0.5;
    float a=(mod(floor(pixel),n)+0.5)/n;
    float b=(mod(floor(pixel)+1.0,n)+0.5)/n;
    vec2 uv_a=portrait?vec2(uv.x,a):vec2(a,uv.y);
    vec2 uv_b=portrait?vec2(uv.x,b):vec2(b,uv.y);
    vec4 c=mix(texture(photo_texture,uv_a),texture(photo_texture,uv_b),fract(pixel));
    return c;
}
'''


class PhotoBlend:
    """One draw, two borrowed textures. Apply user opacity once after blending."""
    def __init__(self):
        info = gpu.types.GPUShaderCreateInfo()
        info.vertex_in(0, 'VEC2', 'pos')
        # Two matrices use the 128-byte Vulkan minimum for push constants.
        # Keep the remaining parameters in a small reusable uniform buffer.
        info.push_constant('MAT4', 'first')
        info.push_constant('MAT4', 'second')
        info.typedef_source('''
            struct PhotoSettings {
                vec4 clip_rect;
                vec4 frame_rect;
                vec4 blend;
                vec4 flags;
            };
        ''')
        info.uniform_buf(0, 'PhotoSettings', 'settings')
        self.settings = gpu.types.GPUUniformBuf(array('f', [0.]*16))
        info.sampler(0, 'FLOAT_2D', 'photo_a')
        info.sampler(1, 'FLOAT_2D', 'photo_b')
        interface = gpu.types.GPUStageInterfaceInfo('blosm_photo_blend')
        interface.smooth('VEC2', 'screen_uv')
        info.vertex_out(interface)
        info.fragment_out(0, 'VEC4', 'fragColor')
        info.vertex_source('void main(){screen_uv=pos;gl_Position=vec4(pos,0.0,1.0);}')
        info.fragment_source(DISPLAY_RGB_GLSL + PANORAMA_GLSL + '''
        vec4 sample_photo(sampler2D img, mat4 projection, vec2 flags) {
            vec3 ray = mat3(projection)*vec3(screen_uv,1.0);
            int orientation = int(flags.x);
            vec4 c;
            float coverage = 1.0;
            if (orientation == 0) {
                if (ray.z <= 0.0) return vec4(0.0);
                vec2 uv = 0.5 + ray.xy/ray.z;
                vec2 d = min(uv,1.0-uv);
                if (min(d.x,d.y) < 0.0) return vec4(0.0);
                c = texture(img,uv);
                // Feather moving image edges, with a sharp native frame at rest.
                coverage = smoothstep(0.0,settings.blend.w,min(d.x,d.y));
            } else {
                c = spherical_photo(img,normalize(ray)+projection[3].xyz,orientation);
            }
            if (flags.y != 0.0 && c.a > 0.00001) c.rgb /= c.a;
            // Match the native flat background and the existing panorama
            // shader respectively. Their color handling differs.
            if (orientation != 0) c.rgb = display_rgb(c.rgb);
            c.a *= coverage;
            return vec4(c.rgb*c.a,c.a);
        }
        void main() {
            if (any(lessThan(gl_FragCoord.xy,settings.clip_rect.xy)) ||
                any(greaterThanEqual(gl_FragCoord.xy,settings.clip_rect.zw))) discard;
            if (any(lessThan(screen_uv,settings.frame_rect.xy)) ||
                any(greaterThan(screen_uv,settings.frame_rect.zw))) {
                fragColor = vec4(0.0,0.0,0.0,settings.blend.z);
                return;
            }
            vec4 c = mix(sample_photo(photo_a,first,settings.flags.xy),
                         sample_photo(photo_b,second,settings.flags.zw),settings.blend.x);
            if (c.a <= 0.00001) discard;
            fragColor = vec4(c.rgb/c.a,c.a*settings.blend.y);
        }''')
        self.shader = gpu.shader.create_from_info(info)
        self.batch = batch_for_shader(self.shader, 'TRI_FAN', {'pos':((-1,-1),(1,-1),(1,1),(-1,1))})

    def draw(self, painter, motion, opacity):
        shader = self.shader
        shader.bind()
        a, b, t = motion.source, motion.target, motion.weight
        shade = a.shade + (b.shade-a.shade)*t
        self.settings.update(array('f', (*painter.pixel_clip(), *motion.bounds,
                         t, opacity, shade, max(.00001,.24*t*(1.-t)),
                         a.orientation or 0, a.ref.premultiplied,
                         b.orientation or 0, b.ref.premultiplied)))
        shader.uniform_block('settings', self.settings)
        shader.uniform_float('first', motion.first)
        shader.uniform_float('second', motion.second)
        shader.uniform_sampler('photo_a', a.ref.texture)
        shader.uniform_sampler('photo_b', b.ref.texture)
        self.batch.draw(shader)


class CaptureView:
    """Snapshot an image's capture pose separately from the user's look."""
    def __init__(self, obj, ref, framing=None, *, orientation=None, navigation=None):
        self.obj, self.ref = obj, ref
        self.key = ref.image['mapillary_image_id']
        self.pose = obj.matrix_world.copy()
        self.position = self.pose.translation.copy()
        self.rotation = self.pose.to_quaternion().normalized()
        self.orientation, self.navigation = orientation, navigation
        self.framing = framing
        self.shade = 0.
        if navigation:
            self.look = Matrix(navigation.matrix()).to_quaternion()
        else:
            self.look = self.rotation
            data = obj.data
            if data.show_passepartout:
                self.shade = data.passepartout_alpha
            w, h = ref.size
            self.fx = horizontal_focal(data, w, h)
            self.fy = self.fx*w/h

    def projection(self, frame):
        """Principal point and focal length in logical viewport pixels."""
        w, h = frame.region.width, frame.region.height
        if self.navigation:
            self.navigation.resize(w,h)
            return w/2, h/2, h/(2*math.tan(self.navigation.fov/2)), w, h
        x, y, width = self.framing.preview(frame, self.ref.size)
        return x, y, width*self.fx, width, width*self.ref.size[1]/self.ref.size[0]

    def sample_matrix(self, rays, look, offset):
        local = self.rotation.inverted()
        matrix = (local @ look).to_matrix() @ rays
        shift = local @ offset
        if self.orientation:
            # Angular flow on a nominal sphere in the panorama shader.
            result = matrix.to_4x4()
            result.translation = shift
            return result
        # Intersect a front-facing plane at a nominal depth. A small motion
        # cue for travel, not a reconstruction of depth from the two photos.
        matrix.col[2] += shift
        return (Matrix.Diagonal((self.fx,self.fy,-1.)) @ matrix).to_4x4()


def _ease(fraction):
    t = min(1., max(0., fraction))
    return t*t*(3.-2.*t)


class CameraMove(Transition):
    """Eased virtual eye with bounded image motion for uncertain depth."""
    def __init__(self, source, target, frame):
        self.delta = target.position-source.position
        self.angle = 2*math.acos(min(1., abs(source.look.dot(target.look))))
        # Give long sequence gaps and large turns more time to be legible.
        self.travel_duration = .42 + .18*self.angle/math.pi + .22*min(1., self.delta.length/60.)
        # Compare actual viewport magnification, including fit, aspect and manual
        # zoom. Choose the ordering once so resizing cannot restart a phase.
        af = source.projection(frame)[2]
        bf = target.projection(frame)[2]
        ratio = max(af,bf)/min(af,bf)
        self.zoom_duration = 0.
        if ratio >= SEPARATE_ZOOM_RATIO:
            self.zoom_duration = min(.32, .14 + .16*math.log2(ratio))
        # Travel at the tighter framing. This crops the wider image during
        # the blend without requiring pixels beyond the narrower photograph.
        self.travel_start = self.zoom_duration if bf > af else 0.
        self.zoom_weight = 0.
        super().__init__(source, target, self.travel_duration+self.zoom_duration)

    def advance(self):
        complete = super().advance()
        if self.zoom_duration:
            # Pose, frame and photo blend share the travel weight. A completed
            # blend can still have a stationary zoom-out left before handoff.
            self.weight = _ease((self.elapsed-self.travel_start)/self.travel_duration)
            zoom_start = 0. if self.travel_start else self.travel_duration
            self.zoom_weight = _ease((self.elapsed-zoom_start)/self.zoom_duration)
        else:
            self.zoom_weight = self.weight
        return complete

    def cue(self):
        """Explain the travel even when the scene contains no meshes."""
        forward = Vector((0,0,-1))
        a, b = self.source.look @ forward, self.target.look @ forward
        turn = math.atan2(a.cross(b).z, a.x*b.x+a.y*b.y)
        if abs(turn) > math.radians(140):
            action = 'Turn around'
        elif abs(turn) > math.radians(40):
            action = 'Turn left' if turn > 0 else 'Turn right'
        else:
            dx, _, dz = self.source.look.inverted() @ self.delta
            if abs(dx) > abs(dz):
                action = 'Move right' if dx > 0 else 'Move left'
            else:
                action = 'Forward' if dz < 0 else 'Back'
        distance = math.hypot(self.delta.x, self.delta.y)
        if distance < .1:
            return action if abs(turn) > math.radians(40) else ''
        return f'{action}  ·  {distance:.1f} m'

    def apply(self, session):
        frame = session.frame
        a, b, t = self.source, self.target, self.weight
        w, h = frame.region.width, frame.region.height
        ax, ay, af, aw, ah = a.projection(frame)
        bx, by, bf, bw, bh = b.projection(frame)
        cx, cy = ax+(bx-ax)*t, ay+(by-ay)*t
        width, height = aw+(bw-aw)*t, ah+(bh-ah)*t
        self.bounds = ((2*cx-width)/w-1., (2*cy-height)/h-1.,
                       (2*cx+width)/w-1., (2*cy+height)/h-1.)
        # Interpolate angular FOV, never millimetres from different sensors.
        fa, fb = 2*math.atan(h/(2*af)), 2*math.atan(h/(2*bf))
        fov = fa+(fb-fa)*self.zoom_weight
        f = h/(2*math.tan(fov/2))
        eye = a.position.lerp(b.position, t)
        look = a.look.slerp(b.look, t).normalized()
        rays = Matrix(((w/(2*f), 0., (w/2-cx)/f),
                       (0., h/(2*f), (h/2-cy)/f),
                       (0., 0., -1.)))
        if a.navigation and b.navigation:
            perspective(session.space, eye, look, fov)
        else:
            session.project_camera(eye, look, fov, cx, cy)

        # Without depth, a full reprojection on large steps or turns would
        # drag foreground objects across the frame or expose empty pixels.
        # Limit only the image effect. The scene travels the full distance.
        flow = self.delta / max(30., 5.*self.delta.length)
        fraction = min(1., math.radians(16)/max(.001, self.angle))
        def sample(view, amount):
            orientation = look if view.orientation else view.look.slerp(look,fraction)
            return view.sample_matrix(rays, orientation, flow*amount)
        self.first = sample(a, t)
        self.second = sample(b, t-1.)
