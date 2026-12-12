# Blender headless: import DAEs from build/levels/rockingham/art/shapes and render views. usage: blender -b -P prev_render.py -- out.png cx cy cz tx ty tz [ortho_scale]
import bpy,sys,math
a=sys.argv[sys.argv.index('--')+1:]
out=a[0];cam=[float(v) for v in a[1:4]];tgt=[float(v) for v in a[4:7]];ortho=float(a[7]) if len(a)>7 else 0
bpy.ops.wm.read_factory_settings(use_empty=True)
import os
D='C:/Users/matt/Documents/GitHub/rockingham-beamng/build/art_src/'
for f in ['rockingham_oval_surface','rockingham_walls','rockingham_fence','rockingham_track_infield','rockingham_track_short','rockingham_track_drag','rockingham_track_pit','rockingham_roads_asphalt','rockingham_roads_dirt','rockingham_verges','rockingham_tunnels','rockingham_lines','rockingham_gantries']+os.environ.get('EXTRA','').split(','):
    p=D+f+'.dae'
    if os.path.exists(p):
        try:bpy.ops.wm.collada_import(filepath=p)
        except Exception as e:print('ERR',f,e)
import json
MAN={m['name']:m['pos'] for m in json.load(open(D+'buildings_manifest.json'))}
for o in bpy.data.objects:
    for k,v in MAN.items():
        if k in o.name and o.type=='MESH':o.location=(v[0],v[1],0)
    if o.name.startswith('Colmesh'):o.hide_render=True
    elif o.type=='MESH':
        m=bpy.data.materials.new('g');m.diffuse_color=(0.6,0.6,0.62,1)
        if 'wall' in o.name.lower() or 'fence' in o.name.lower():m.diffuse_color=(0.9,0.3,0.3,1)
        if 'tunnel' in o.name.lower():m.diffuse_color=(0.9,0.8,0.2,1)
        if 'line' in o.name.lower():m.diffuse_color=(1,1,0.2,1)
        if 'road' in o.name.lower():m.diffuse_color=(0.25,0.25,0.3,1)
        if 'build' in o.name.lower():m.diffuse_color=(0.5,0.6,0.8,1)
        o.data.materials.clear();o.data.materials.append(m)
sc=bpy.context.scene
w=bpy.data.worlds.new('w');sc.world=w;w.use_nodes=False;w.color=(0.7,0.8,0.95)
sun=bpy.data.lights.new('s','SUN');sun.energy=4;so=bpy.data.objects.new('s',sun);sc.collection.objects.link(so);so.rotation_euler=(math.radians(50),0,math.radians(30))
c=bpy.data.cameras.new('c');co=bpy.data.objects.new('c',c);sc.collection.objects.link(co);co.location=cam
if ortho:c.type='ORTHO';c.ortho_scale=ortho;c.clip_end=5000
else:c.clip_end=10000;c.lens=35
import mathutils
d=mathutils.Vector(tgt)-mathutils.Vector(cam);co.rotation_euler=d.to_track_quat('-Z','Y').to_euler();sc.camera=co
sc.render.engine='BLENDER_WORKBENCH';sc.render.resolution_x=1600;sc.render.resolution_y=900;sc.render.filepath=out
sc.display.shading.light='STUDIO';sc.display.shading.color_type='MATERIAL'
bpy.ops.render.render(write_still=True)
