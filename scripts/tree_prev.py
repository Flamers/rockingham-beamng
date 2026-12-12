import bpy,sys,math,mathutils
bpy.ops.wm.read_factory_settings(use_empty=True)
bpy.ops.wm.collada_import(filepath='C:/Users/matt/Documents/GitHub/rockingham-beamng/build/levels/rockingham/art/forest/rockingham_pine.dae')
img=bpy.data.images.load('C:/Users/matt/Documents/GitHub/rockingham-beamng/build/levels/rockingham/art/textures/rockingham_pine_needles.color.png')
for o in bpy.data.objects:
    if o.type=='MESH':
        for i,sl in enumerate(o.material_slots):
            m=bpy.data.materials.new('m'+str(i));m.use_nodes=True;nt=m.node_tree;bs=nt.nodes['Principled BSDF']
            if 'needles' in sl.material.name:
                t=nt.nodes.new('ShaderNodeTexImage');t.image=img;nt.links.new(t.outputs[0],bs.inputs['Base Color']);nt.links.new(t.outputs[1],bs.inputs['Alpha']);m.blend_method='CLIP'
            else:bs.inputs['Base Color'].default_value=(0.35,0.22,0.15,1)
            o.material_slots[i].material=m
sc=bpy.context.scene;w=bpy.data.worlds.new('w');sc.world=w;w.color=(0.7,0.8,0.95)
sun=bpy.data.lights.new('s','SUN');sun.energy=4;so=bpy.data.objects.new('s',sun);sc.collection.objects.link(so);so.rotation_euler=(math.radians(50),0,math.radians(30))
c=bpy.data.cameras.new('c');co=bpy.data.objects.new('c',c);sc.collection.objects.link(co);co.location=(14,-16,5);co.rotation_euler=(mathutils.Vector((0,0,5.5))-co.location).to_track_quat('-Z','Y').to_euler();sc.camera=co
sc.render.engine='BLENDER_EEVEE_NEXT';sc.render.resolution_x=700;sc.render.resolution_y=900;sc.render.filepath=sys.argv[-1]
bpy.ops.render.render(write_still=True)
