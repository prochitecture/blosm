"""Upload transient image bytes and project only the visible tile rectangles."""
import gpu
import imbuf
import numpy as np
from gpu_extras.batch import batch_for_shader
from mathutils import Matrix

from .image_data import image_info


def upload(spec, tile, data):
    z, x, y = tile
    w, h = spec.levels[z]
    tw, th = spec.tile_width, spec.tile_height
    width, height, orientation = image_info(data)
    if (orientation != 1 or width not in (tw, min(tw, w-x*tw))
            or height not in (th, min(th, h-y*th))):
        raise ValueError('Unexpected tile size or orientation')
    # No Blender IDs, files, packing or undo snapshots. The ImBuf exposes its
    # bytes bottom-to-top, the same storage order as GPUTexture.
    image = imbuf.load_from_buffer(data)
    try:
        if image.buffer_type != 'BYTE' or tuple(image.size) != (width, height):
            raise ValueError('Expected an 8-bit tile')
        with image.with_buffer() as pixels:
            rgba = np.asarray(pixels, dtype=np.float32)
            if rgba.shape != (height, width, 4):
                raise ValueError('Unsupported tile format')
            rgba *= 1./255
            buffer = gpu.types.Buffer('FLOAT', rgba.size, rgba)
            return gpu.types.GPUTexture((width, height), format='RGBA8', data=buffer)
    finally:
        image.free()


def update_mask(page):
    """One texel per resident detail tile. Never composite a preview beneath it."""
    keys = frozenset(key for key in page.textures if key[0])
    if page.detail_keys == keys:
        return
    page.mask = None
    if keys:
        # detail() selects a single level. Missing tiles keep their preview.
        spec = page.spec
        w, h = spec.levels[next(iter(keys))[0]]
        page.grid = w/spec.tile_width, h/spec.tile_height
        cols, rows = (int(np.ceil(n)) for n in page.grid)
        mask = np.zeros((rows, cols), dtype=np.float32)
        for _, x, y in keys:
            mask[y, x] = 1.
        data = gpu.types.Buffer('FLOAT', mask.size, mask)
        page.mask = gpu.types.GPUTexture((cols, rows), format='R32F', data=data)
    page.detail_keys = keys


class Projector:
    def __init__(self):
        info = gpu.types.GPUShaderCreateInfo()
        info.vertex_in(0, 'VEC2', 'pos')
        info.push_constant('MAT4', 'rays')
        info.push_constant('VEC4', 'viewport_rect')
        info.push_constant('VEC4', 'tile_rect')
        info.push_constant('VEC4', 'extent')
        info.sampler(0, 'FLOAT_2D', 'tex')
        info.sampler(1, 'FLOAT_2D', 'coverage')
        interface = gpu.types.GPUStageInterfaceInfo('blosm_tile_interface')
        interface.smooth('VEC3', 'ray')
        info.vertex_out(interface)
        info.fragment_out(0, 'VEC4', 'fragColor')
        info.vertex_source("""
            void main() {
                vec2 p = mix(tile_rect.xy, tile_rect.zw, pos);
                ray = mat3(rays) * vec3(p, 1.0);
                gl_Position = vec4(viewport_rect.xy + viewport_rect.zw * p, 0.0, 1.0);
            }
        """)
        info.fragment_source("""
            void main() {
                float u = length(ray.xz) < 1.e-8 ? 0.5 :
                    fract(0.5 + atan(ray.x, -ray.z) / 6.28318530718);
                float v = 0.5 - atan(ray.y, length(ray.xz)) / 3.14159265359;
                vec2 pano = vec2(u, min(v, 0.99999994));
                vec2 detail_grid = rays[3].xy;
                if (detail_grid.x > 0.0 &&
                    texelFetch(coverage, ivec2(pano * detail_grid), 0).r > 0.5) discard;
                vec2 uv = pano * extent.xy - extent.zw;
                if (any(lessThan(uv,vec2(0.0))) || any(greaterThanEqual(uv,vec2(1.0)))) discard;
                vec2 edge = 0.5 / vec2(textureSize(tex,0));
                // Filter up to the final real texel, never into edge padding.
                uv = clamp(uv, edge, min(vec2(1.0), extent.xy-extent.zw)-edge);
                uv.y = 1.0 - uv.y;
                fragColor = vec4(texture(tex, uv).rgb, rays[3].z);
            }
        """)
        self.shader = gpu.shader.create_from_info(info)
        self.batch = batch_for_shader(self.shader, 'TRI_FAN', {'pos': ((0,0),(1,0),(1,1),(0,1))})

    def draw(self, frame, page, weight=1.):
        shader = self.shader
        shader.bind()
        r, a = frame.region, frame.available
        shader.uniform_float('viewport_rect', ((2*a.x+a.width)/r.width-1,
            (2*a.y+a.height)/r.height-1, a.width/r.width, a.height/r.height))
        # Only the 3x3 block transforms rays. Pack grid size and alpha into
        # the unused column to stay within Vulkan's 128-byte push constant limit.
        rays = Matrix(page.rays).transposed().to_4x4()
        rays[2][3] = weight
        previous = None
        spec = page.spec
        for key, rect in page.rects.items():
            texture = page.textures.get(key)
            if texture is None:
                continue
            z, x, y = key
            preview = z == 0 and page.mask is not None
            if preview != previous:
                rays[0][3], rays[1][3] = page.grid if preview else (0.,0.)
                shader.uniform_float('rays', rays)
                shader.uniform_sampler('coverage', page.mask if preview else texture)
                previous = preview
            w, h = spec.levels[z]
            shader.uniform_float('extent', (w/texture.width, h/texture.height,
                x*spec.tile_width/texture.width, y*spec.tile_height/texture.height))
            shader.uniform_float('tile_rect', rect)
            shader.uniform_sampler('tex', texture)
            self.batch.draw(shader)
