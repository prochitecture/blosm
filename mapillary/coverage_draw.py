"""One shader and bounded immutable batches per map. Tile origins stay in doubles on CPU."""
import gpu
import numpy as np

from .coverage_geometry import CAMERA_ZOOM
from .tiles import ZOOM


class Renderer:
    def __init__(self):
        info = gpu.types.GPUShaderCreateInfo()
        info.vertex_in(0,'VEC4','record')
        for uniform in ('cell','canvas','clip_rect'):
            info.push_constant('VEC4',uniform)
        iface = gpu.types.GPUStageInterfaceInfo('blosm_coverage')
        iface.smooth('VEC2','local')
        iface.flat('VEC2','symbol')
        info.vertex_out(iface)
        info.fragment_out(0,'VEC4','fragColor')
        # Triangle quads avoid wide-line / point-size dependencies on GPU backends.
        info.vertex_source("""
        void main(){
            int i = gl_VertexID % 6;
            vec2 corner = vec2((i==1 || i==2 || i==4) ? 1.0 : -1.0,
                               (i==2 || i==4 || i==5) ? 1.0 : -1.0);
            vec2 pos = cell.xy + vec2(record.x,-record.y)*cell.z;
            if(cell.w>0.0){
                vec2 d = (record.zw-record.xy)*vec2(1.0,-1.0)*cell.z;
                float L = length(d);
                vec2 t = L>0.001 ? d/L : vec2(1.0,0.0);
                local = corner*vec2(0.5*L+2.5,2.5);
                pos += d*0.5 + t*local.x + vec2(-t.y,t.x)*local.y;
                symbol = vec2(0.5*L,1.0);
            } else {
                // Reuse the same batch at both zooms. At z18 every camera
                // gets a small dot quad, including panoramas (heading -2).
                float heading = canvas.w>0.0 ? record.z : -1.0;
                float extent = heading>=0.0 ? 3.0 : (heading < -1.5 ? 2.1 : 1.0);
                local = corner*(canvas.z*extent+1.0);
                float a = radians(heading);
                vec2 n = vec2(sin(a),cos(a));
                pos += n*local.y + vec2(n.y,-n.x)*local.x;
                symbol = vec2(heading,0.0);
            }
            gl_Position = vec4(pos*2.0/canvas.xy-1.0,0.0,1.0);
        }""")
        info.fragment_source("""
        void main(){
            if(any(lessThan(gl_FragCoord.xy,clip_rect.xy)) ||
               any(greaterThanEqual(gl_FragCoord.xy,clip_rect.zw))) discard;
            if(symbol.y>0.5){
                float d = length(vec2(max(0.0,abs(local.x)-symbol.x),local.y));
                fragColor = vec4(0.005,0.49,0.18,0.72*(1.0-smoothstep(0.8,1.7,d)));
            } else {
                float radius = canvas.z;
                float r = length(local);
                float d = r-radius;
                float halo = 0.0;
                if(symbol.x < -1.5){
                    // A translucent annulus leaves a gap around the position dot.
                    float ring = max(1.23*radius-r,r-2.1*radius);
                    halo = 0.48*(1.0-smoothstep(-0.45,0.45,ring));
                } else if(symbol.x>=0.0){
                    // Positive local Y points along the compass heading. The
                    // fixed 72 degree fan is a direction cue, not a measured FOV.
                    float side = abs(local.x)*0.809017-local.y*0.587785;
                    float sector = max(side,r-3.0*radius);
                    halo = 0.54*(1.0-smoothstep(-0.45,0.45,sector));
                }
                halo *= canvas.w;
                float edge = canvas.w*smoothstep(-1.25,-0.45,d);
                vec3 ink = mix(vec3(0.0,0.30,0.095),vec3(1.0),edge);
                float dotAlpha = 1.0-smoothstep(-0.45,0.45,d);
                float alpha = dotAlpha+(1.0-dotAlpha)*halo;
                vec3 rgb = mix(vec3(0.0,0.48,0.17),ink,dotAlpha/max(alpha,0.0001));
                fragColor = vec4(rgb,alpha);
            }
        }""")
        self.shader = gpu.shader.create_from_info(info)
        self.format = gpu.types.GPUVertFormat()
        self.format.attr_add(id='record',comp_type='F32',len=4,fetch_mode='FLOAT')

    def batch(self, data):
        values = np.frombuffer(data,dtype=np.float32).reshape(-1,4).repeat(6,axis=0)
        buffer = gpu.types.GPUVertBuf(format=self.format,len=len(values))
        buffer.attr_fill(id='record',data=values)
        return gpu.types.GPUBatch(type='TRIS',buf=buffer)

    def draw(self, painter, view, batches):
        frame = painter.frame.region
        shader = self.shader
        shader.bind()
        # Fade in sectors, rings and the white edge during the animated
        # step from z18 to z19. No additional tile work or batch uploads.
        detail = min(1.,max(0.,view.zoom-CAMERA_ZOOM))
        radius = 3.25+2.25*detail
        shader.uniform_float('canvas',(frame.width,frame.height,radius,detail))
        for line in (True,False):
            for tile,parts in batches.items():
                if not parts[line]:
                    continue
                # A cached target tile can be ready partway through animated
                # zoom. Keep its markers hidden until the display catches up.
                if not line and tile[0]==ZOOM and view.zoom<CAMERA_ZOOM:
                    continue
                r = view.tile_rect(*tile)
                shader.uniform_float('cell',(r.x,r.y+r.height,r.width,float(line)))
                # MVT paths may extend into a neighboring tile's buffer.
                if line:
                    with painter.clip(r):
                        clip = painter.pixel_clip()
                else:
                    clip = painter.pixel_clip()
                shader.uniform_float('clip_rect',clip)
                for batch in parts[line]:
                    batch.draw(shader)
