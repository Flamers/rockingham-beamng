"""Phase E: original textures (chain-link fence alpha, seat rows). Run from scripts/. ambientCG sets are copied by hand (see CREDITS_LICENSES.md)."""
import numpy as np
from PIL import Image,ImageDraw
T='../build/levels/rockingham/art/textures/'
S=2048;im=Image.new('L',(S,S),0);d=ImageDraw.Draw(im);step=S//8
for k in range(-8,17):
    d.line([(0,k*step),(S,k*step+S)],fill=255,width=46);d.line([(0,k*step+S),(S,k*step)],fill=255,width=46)
a=np.asarray(im.resize((512,512),Image.LANCZOS));rgb=np.zeros((512,512,3),np.uint8);rgb[:]=(120,124,128)
Image.fromarray(np.dstack([rgb,a])).save(T+'rockingham_fence_BaseColorA.png')
s=np.zeros((512,512,3),np.uint8);s[:]=(70,72,78)
for r in range(8):
    y0=r*64;s[y0+8:y0+40]=(40,70,120) if r%2==0 else (150,30,35);s[y0:y0+8]=(110,110,115);s[y0+40:y0+64]=(90,92,98)
for c in range(0,512,128):s[:,c:c+3]=(200,200,205)
Image.fromarray(s).save(T+'rockingham_seats_Color.png')
# ---- original procedural facade textures for the building meshes (one tile = 6 m wide x 4 m tall)
rng=np.random.default_rng(5);W,H=512,512
def noise(a,amp=6):return np.clip(a.astype(float)+rng.normal(0,amp,a.shape[:2])[...,None],0,255).astype(np.uint8)
def rect(img,x0,y0,x1,y1,col):img[y0:y1,x0:x1]=col
o=np.zeros((H,W,3),np.uint8);o[:]=(205,200,190);rect(o,0,H-24,W,H,(150,148,142));rect(o,0,0,W,18,(170,168,160))      # panel wall, plinth, eave band
rect(o,60,154,450,384,(64,92,116))
for k in range(0,391,130):rect(o,60+k,154,66+k,384,(58,58,64))
rect(o,60,154,450,160,(58,58,64));rect(o,60,378,450,384,(58,58,64));rect(o,54,384,456,394,(185,182,174))
for y in range(160,378):o[y,66:444]=np.clip(o[y,66:444]+np.array([0,0,0])+int(20*(1-(y-160)/218))-8,0,255)
Image.fromarray(noise(o)).save(T+'rockingham_facade_office.color.png')
s=np.zeros((H,W,3),np.uint8);s[:]=(150,156,152)
for x in range(0,W,12):s[:,x:x+4]=(132,138,134)
rect(s,96,102,416,H,(196,196,190))
for y in range(102,H,16):rect(s,96,y,416,y+2,(150,150,146))
rect(s,88,94,424,106,(110,112,110));rect(s,0,H-14,W,H,(120,120,116))
Image.fromarray(noise(s)).save(T+'rockingham_facade_shed.color.png')
b=np.zeros((H,W,3),np.uint8);b[:]=(186,179,166)
for y in range(0,H,16):rect(b,0,y,W,y+1,(165,158,146))
for x in range(0,W,32):rect(b,x,0,x+1,H,(172,165,153))
rect(b,190,150,320,226,(62,88,110));rect(b,184,144,326,150,(90,90,92));rect(b,184,226,326,232,(90,90,92));rect(b,0,H-22,W,H,(140,138,132))
Image.fromarray(noise(b)).save(T+'rockingham_facade_block.color.png')
