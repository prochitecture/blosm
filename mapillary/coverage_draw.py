"""One shader and bounded immutable batches per map. Tile origins stay in doubles on CPU."""
import gpu
import numpy as np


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
                local = corner*(canvas.z*2.15+1.0);
                float a = radians(record.z);
                vec2 n = vec2(sin(a),cos(a));
                pos += n*local.y + vec2(n.y,-n.x)*local.x;
                symbol = vec2(record.z,0.0);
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
                float d = length(local)-radius;
                if(symbol.x < -1.5)
                    d = max(d,-d-radius*0.52);
                else if(canvas.w>=17.5 && symbol.x>=0.0)
                    d = min(d,max(-local.y,abs(local.x)*0.82+local.y*0.48-radius));
                float edge = smoothstep(-1.25,-0.45,d);
                vec3 ink = mix(vec3(0.0,0.30,0.095),vec3(1.0),edge);
                fragColor = vec4(ink,1.0-smoothstep(-0.45,0.45,d));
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
        radius = min(5.5,max(2.2,(view.zoom-12)*.82))
        shader.uniform_float('canvas',(frame.width,frame.height,radius,view.zoom))
        for line in (True,False):
            for tile,parts in batches.items():
                if not parts[line]:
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
