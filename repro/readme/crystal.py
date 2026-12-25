"""Path-traced README picture of the (S-MBA)2PbI4 crystal at 298 K with one beam along the layers and one through them.
Lead, iodine, carbon and nitrogen sit at the measured positions. Hydrogen is left out, atoms are drawn small and the two
light waves are not to scale. STRUCTURE is structs/t298.json as written by ../06_direction/code/build.py.
Needs Python 3.11 with bpy 4.5.3 (Blender) and a Metal GPU; other devices need another compute_device_type.
Usage: crystal.py STRUCTURE OUT.png 2400 1160 192"""
import bpy,json,sys,numpy as np
from mathutils import Vector
src,out,W,H,N=sys.argv[1],sys.argv[2],*map(int,sys.argv[3:6])
d=json.load(open(src)); A=np.array(d['cell']); X=np.array(d['xyz']); el=np.array(d['el'])
bpy.ops.wm.read_factory_settings(use_empty=True); S=bpy.context.scene
nx,ny=9,4
def mat(name,col,rough=.35,metal=0,trans=0,emit=None,strength=0,ior=1.45,coat=0,alpha=1):
    m=bpy.data.materials.new(name); m.use_nodes=True; b=m.node_tree.nodes['Principled BSDF']; b.inputs['Base Color'].default_value=(*col,1); b.inputs['Roughness'].default_value=rough; b.inputs['Metallic'].default_value=metal; b.inputs['Transmission Weight'].default_value=trans; b.inputs['IOR'].default_value=ior; b.inputs['Coat Weight'].default_value=coat; b.inputs['Alpha'].default_value=alpha
    if emit: b.inputs['Emission Color'].default_value=(*emit,1); b.inputs['Emission Strength'].default_value=strength
    return m
M=dict(oct=mat('oct',(1.0,.33,.06),.2,0,.62,ior=1.3,coat=.7),I=mat('I',(.23,.10,.50),.22,0,0,coat=.6),C=mat('C',(.42,.47,.60),.5),N=mat('N',(.16,.42,.95),.35),Pb=mat('Pb',(.9,.75,.5),.3,.6))
def mesh(name,v,f,m,smooth=False):
    me=bpy.data.meshes.new(name); me.from_pydata([tuple(p) for p in v],[],[tuple(p) for p in f]); me.update(); me.materials.append(m); o=bpy.data.objects.new(name,me); S.collection.objects.link(o)
    if smooth: me.polygons.foreach_set('use_smooth',[True]*len(me.polygons))
    return o
def balls(name,P,r,m,sub=3):
    if not len(P): return
    par=mesh(name+'_p',P,[],m); bpy.ops.mesh.primitive_ico_sphere_add(subdivisions=sub,radius=r); o=bpy.context.object; o.data.materials.append(m); o.data.polygons.foreach_set('use_smooth',[True]*len(o.data.polygons)); o.parent=par; par.instance_type='VERTS'
def sticks(name,P,Q,r,m,k=10):
    V=[];F=[]; a=np.linspace(0,2*np.pi,k,endpoint=False)
    for p,q in zip(P,Q):
        t=q-p; t=t/np.linalg.norm(t); u=np.cross(t,[0,0,1] if abs(t[2])<.9 else [1,0,0]); u/=np.linalg.norm(u); w=np.cross(t,u); n=len(V); ring=r*(np.cos(a)[:,None]*u+np.sin(a)[:,None]*w); V+=list(p+ring)+list(q+ring); F+=[(n+i,n+(i+1)%k,n+k+(i+1)%k,n+k+i) for i in range(k)]
    if V: mesh(name,V,F,m,True)
R=[]; E=[]
for i in range(-1,nx+1):
    for j in range(-1,ny+1):
        for k in (-1,0,1): R.append(X+np.array([i,j,k])@A); E.append(el)
R=np.concatenate(R); E=np.concatenate(E); org=np.array([(nx/2),(ny/2),.5])@A; R=R-org
zc=A[2,2]; pbz=np.unique(np.round(sorted(R[E=='Pb'][:,2]),1)); lay=[]
for z in pbz:
    if not lay or z-lay[-1]>4: lay.append(z)
mid=sorted(lay,key=abs)[:3]; lo,hi=min(mid)-8.2,max(mid)+8.2; Lx,Ly=nx*A[0,0]/2,ny*A[1,1]/2
from itertools import product
# whole ions only: octahedra by lead position, cations by nitrogen position
pb=R[(E=='Pb')&(abs(R[:,0])<Lx)&(abs(R[:,1])<Ly)&(R[:,2]>lo)&(R[:,2]<hi)]; io=R[E=='I']; V=[];F=[]; used=set()
from numpy.linalg import norm
for p in pb:
    dd=norm(io-p,axis=1); n=np.argsort(dd)[:6]; used|=set(n); q=io[n]; c=q-p; b=len(V); V+=list(p+c*.97)
    for t in product(range(6),repeat=3):
        if t[0]<t[1]<t[2]:
            a=[c[i] for i in t]
            if all(np.dot(a[x],a[y])>-4 for x,y in ((0,1),(0,2),(1,2))):
                nrm=np.cross(a[1]-a[0],a[2]-a[0]); F.append([b+i for i in (t if np.dot(nrm,a[0])>0 else (t[0],t[2],t[1]))])
o=mesh('octahedra',V,F,M['oct']); bv=o.modifiers.new('b','BEVEL'); bv.width=.12; bv.segments=2
balls('iodine',io[sorted(used)],.62,M['I']); balls('lead',pb,.45,M['Pb'],2)
heavy=(E=='C')|(E=='N'); P=R[heavy]; e=E[heavy]; keep=(abs(P[:,0])<Lx+3)&(abs(P[:,1])<Ly+3)&(P[:,2]>lo-4)&(P[:,2]<hi+4); P,e=P[keep],e[keep]
cellid={}
for i,p in enumerate(P): cellid.setdefault(tuple((p//2).astype(int)),[]).append(i)
bonds=[]
for (a,b,c),ii in cellid.items():
    for da,db,dc in product((-1,0,1),repeat=3):
        for jx in cellid.get((a+da,b+db,c+dc),[]):
            for i in ii:
                if i<jx and norm(P[i]-P[jx])<1.65: bonds.append((i,jx))
# connected molecules
g=list(range(len(P)))
def find(i):
    while g[i]!=i: g[i]=g[g[i]]; i=g[i]
    return i
for i,j in bonds: g[find(i)]=find(j)
root=np.array([find(i) for i in range(len(P))]); ok=np.zeros(len(P),bool)
for r in np.unique(root):
    s=root==r; n=P[s&(e=='N')]
    if s.sum()==9 and len(n)==1 and abs(n[0][0])<Lx and abs(n[0][1])<Ly and lo<P[s][:,2].mean()<hi and min(abs(n[0][2]-m) for m in mid)<5.5: ok|=s
bonds=[(i,j) for i,j in bonds if ok[i] and ok[j]]
balls('carbon',P[ok&(e=='C')],.27,M['C'],2); balls('nitrogen',P[ok&(e=='N')],.36,M['N'],2); sticks('bonds',[P[i] for i,j in bonds],[P[j] for i,j in bonds],.15,M['C'])
def helix(name,c,ax,length,rad,turns,r,col,s,phase=0,taper=None):
    cu=bpy.data.curves.new(name,'CURVE'); cu.dimensions='3D'; cu.bevel_depth=r; cu.bevel_resolution=6; n=900; sp=cu.splines.new('POLY'); sp.points.add(n-1); ax=np.array(ax,float); u=np.array([0,1.,0]) if ax[0] else np.array([1.,0,0]); w=np.cross(ax,u)
    for i in range(n):
        t=i/(n-1); a=2*np.pi*turns*t+phase; p=np.array(c)+ax*(t-.5)*length+rad*(np.cos(a)*u+np.sin(a)*w); sp.points[i].co=(*p,1); sp.points[i].radius=taper(t) if taper else 1
    m=mat(name,col,.3,emit=col,strength=s); cu.materials.append(m); o=bpy.data.objects.new(name,cu); S.collection.objects.link(o)
    K=int(turns*22); sp_=[]; ax_=[]
    for i in range(1,K):
        q=i/K; a_=2*np.pi*turns*q+phase; o_=np.array(c)+ax*(q-.5)*length; ax_.append(o_); sp_.append(o_+rad*(np.cos(a_)*u+np.sin(a_)*w))
    ms=mat(name+'s',col,.4,emit=col,strength=s*.55); sticks(name+'spokes',ax_,sp_,r*.17,ms,6); sticks(name+'axis',[np.array(c)-ax*length/2],[np.array(c)+ax*length/2],r*.22,ms,6)
ed=lambda t:min(1,t/.06,(1-t)/.06)
from pathlib import Path
cfg=json.load(open(Path(__file__).with_name('crystal_scene.json')))
for h in cfg['helices']: helix(h['name'],h['c'],h['ax'],h['len'],h['rad'],h['turns'],h['r'],h['col'],h['s'],h.get('phase',0),ed)
# camera, lights, background
cam=bpy.data.cameras.new('c'); co=bpy.data.objects.new('c',cam); S.collection.objects.link(co); S.camera=co; co.location=cfg['cam']; t=Vector(cfg['look']); co.rotation_euler=(t-co.location).to_track_quat('-Z','Y').to_euler(); cam.lens=cfg['lens']; cam.dof.use_dof=True; cam.dof.focus_distance=cfg['focus']; cam.dof.aperture_fstop=cfg['f']; cam.clip_end=1000
for l in cfg['lights']:
    L=bpy.data.lights.new(l['n'],'AREA'); L.energy=l['e']; L.size=l['size']; L.color=l['col']; lo_=bpy.data.objects.new(l['n'],L); S.collection.objects.link(lo_); lo_.location=l['p']; lo_.rotation_euler=(Vector((0,0,0))-Vector(l['p'])).to_track_quat('-Z','Y').to_euler()
w=bpy.data.worlds.new('w'); S.world=w; w.use_nodes=True; nt=w.node_tree; bg=nt.nodes['Background']; tc=nt.nodes.new('ShaderNodeTexCoord'); sep=nt.nodes.new('ShaderNodeSeparateXYZ'); ramp=nt.nodes.new('ShaderNodeValToRGB'); nt.links.new(tc.outputs['Window'],sep.inputs[0]); nt.links.new(sep.outputs[cfg.get('grad','X')],ramp.inputs[0]); nt.links.new(ramp.outputs[0],bg.inputs[0]); cr=ramp.color_ramp; cr.elements[0].color=(*cfg['bg'][0],1); cr.elements[1].color=(*cfg['bg'][-1],1)
for i,c in enumerate(cfg['bg'][1:-1]): z=cr.elements.new((i+1)/(len(cfg['bg'])-1)); z.color=(*c,1)
bg.inputs[1].default_value=cfg.get('bgs',1)
S.render.engine='CYCLES'; p=bpy.context.preferences.addons['cycles'].preferences; p.compute_device_type='METAL'; p.get_devices()
for x in p.devices: x.use=x.type=='METAL'
S.cycles.device='GPU'; S.cycles.samples=N; S.cycles.use_denoising=True; S.cycles.denoiser='OPENIMAGEDENOISE'; S.cycles.max_bounces=10; S.render.resolution_x=W; S.render.resolution_y=H; S.render.resolution_percentage=100; S.view_settings.view_transform=cfg.get('view','Standard'); S.view_settings.exposure=cfg.get('exp',0); S.render.filepath=out; S.render.image_settings.file_format='PNG'
if cfg.get('bloom',1):
    S.use_nodes=True; ct=S.node_tree; gl=ct.nodes.new('CompositorNodeGlare'); 
    try: gl.glare_type='BLOOM'
    except Exception: gl.glare_type='FOG_GLOW'
    for k,v in (('Threshold',1.2),('Strength',cfg.get('glow',.35)),('Size',.6)):
        try: gl.inputs[k].default_value=v
        except Exception: pass
    rl=ct.nodes.new('CompositorNodeRLayers'); cp=ct.nodes.new('CompositorNodeComposite'); ct.links.new(rl.outputs[0],gl.inputs[0]); ct.links.new(gl.outputs[0],cp.inputs[0])
print('layers',mid,'octahedra',len(pb),'molecule atoms',ok.sum(),'extent',Lx,Ly,lo,hi); bpy.ops.render.render(write_still=True)
