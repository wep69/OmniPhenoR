#!/usr/bin/env python3
"""Regenerate deterministic OmniPhenoR physical image fixtures.

Developer-only script. It is not imported or executed by the R package.
Requires numpy, pandas and Pillow.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw
import hashlib

ROOT = Path(__file__).resolve().parents[2]
IMG = ROOT / "inst" / "extdata" / "images"
TRUTH = ROOT / "inst" / "extdata" / "truth"
IMG.mkdir(parents=True, exist_ok=True)
TRUTH.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(260824)

def sha256(path):
    h=hashlib.sha256()
    with open(path,"rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):
            h.update(b)
    return h.hexdigest()

def save_png(a,p):
    Image.fromarray(a).save(p,format="PNG",optimize=False)

# Single leaf ------------------------------------------------------------
H,W=160,192
yy,xx=np.mgrid[0:H,0:W]
cx,cy=96,80
theta=np.deg2rad(-8)
xr=(xx-cx)*np.cos(theta)+(yy-cy)*np.sin(theta)
yr=-(xx-cx)*np.sin(theta)+(yy-cy)*np.cos(theta)
ang=np.arctan2(yr/43,xr/70)
rad=np.sqrt((xr/70)**2+(yr/43)**2)
leaf=rad <= 1+0.035*np.sin(18*ang)
lesion=(
    (((xx-72)/15)**2+((yy-72)/11)**2<=1) |
    (((xx-122)/12)**2+((yy-93)/9)**2<=1) |
    (((xx-105)/8)**2+((yy-58)/7)**2<=1)
) & leaf
vein=(np.abs(yr-0.04*np.sin(xr/7))<=1.7)&leaf
vein |= (np.abs(yr-0.24*xr-7)<=1.1)&leaf&(xr>-35)&(xr<5)
vein |= (np.abs(yr+0.20*xr+6)<=1.1)&leaf&(xr>0)&(xr<40)
bg=np.zeros((H,W,3)); bg[:]=[.90,.88,.84]
texture=.018*np.sin(xx/3.3)+.014*np.cos(yy/4.7)+rng.normal(0,.012,(H,W))
a=bg.copy()
a[...,0][leaf]=.17+.4*texture[leaf]
a[...,1][leaf]=.56+.8*texture[leaf]
a[...,2][leaf]=.14+.3*texture[leaf]
a[...,0][vein]=.30; a[...,1][vein]=.52; a[...,2][vein]=.18
a[...,0][lesion]=.53; a[...,1][lesion]=.29; a[...,2][lesion]=.12
a=np.clip(np.round(a*255),0,255).astype(np.uint8)
save_png(a,IMG/"leaf_rgb.png")
save_png((leaf*255).astype(np.uint8),IMG/"leaf_mask.png")
save_png((lesion*255).astype(np.uint8),IMG/"lesion_mask.png")
gray=np.round(.2126*a[...,0]+.7152*a[...,1]+.0722*a[...,2]).astype(np.uint8)
save_png(gray,IMG/"leaf_gray.png")
pd.DataFrame([{
    "file":"leaf_rgb.png","width":W,"height":H,
    "leaf_area_px":int(leaf.sum()),
    "lesion_area_px":int(lesion.sum()),
    "severity_percent":100*lesion.sum()/leaf.sum()
}]).to_csv(TRUTH/"leaf_truth.csv",index=False)

# Canopy ---------------------------------------------------------------
Hc,Wc=192,256
canopy=np.zeros((Hc,Wc,3)); canopy[:]=[.50,.38,.24]
canopy += rng.normal(0,.012,canopy.shape)
boxes=[]
centers=[(38,40),(96,38),(158,42),(218,38),
         (36,96),(96,98),(158,96),(220,96),
         (38,152),(97,150),(160,151),(218,150)]
Y,X=np.mgrid[0:Hc,0:Wc]
for i,(cx0,cy0) in enumerate(centers,1):
    rx=16+(i%3)*2; ry=13+(i%2)*2
    ang=np.deg2rad((-12+i*5)%25-12)
    xr=(X-cx0)*np.cos(ang)+(Y-cy0)*np.sin(ang)
    yr=-(X-cx0)*np.sin(ang)+(Y-cy0)*np.cos(ang)
    m=(xr/rx)**2+(yr/ry)**2<=1
    canopy[...,0][m]=.12+.015*(i%4)
    canopy[...,1][m]=.50+.025*(i%3)
    canopy[...,2][m]=.11+.010*(i%2)
    ys,xs=np.where(m)
    boxes.append(dict(
      object_id=f"plant_{i:02d}",class_="plant",
      xmin=int(xs.min()),ymin=int(ys.min()),
      xmax=int(xs.max()+1),ymax=int(ys.max()+1),
      centroid_x=float(xs.mean()),centroid_y=float(ys.mean()),
      mask_area_px=int(m.sum())
    ))
canopy=np.clip(np.round(canopy*255),0,255).astype(np.uint8)
save_png(canopy,IMG/"canopy_rgb.png")
bt=pd.DataFrame(boxes).rename(columns={"class_":"class"})
bt.to_csv(TRUTH/"canopy_boxes.csv",index=False)
lines=[]
for _,b in bt.iterrows():
    bw=b.xmax-b.xmin; bh=b.ymax-b.ymin
    lines.append(
      f"0 {(b.xmin+b.xmax)/2/Wc:.10f} {(b.ymin+b.ymax)/2/Hc:.10f} "
      f"{bw/Wc:.10f} {bh/Hc:.10f}"
    )
(TRUTH/"canopy_boxes_yolo.txt").write_text("\n".join(lines)+"\n")
pd.DataFrame([{"class_id":0,"class":"plant"}]).to_csv(
    TRUTH/"canopy_class_map.csv",index=False)

# Overlapping instances ------------------------------------------------
Hm,Wm=192,256
multi=np.zeros((Hm,Wm,3)); multi[:]=[.88,.86,.81]
label=np.zeros((Hm,Wm),dtype=np.uint16)
Y,X=np.mgrid[0:Hm,0:Wm]
specs=[
 (1,76,90,50,24,-22,(.19,.53,.16)),
 (2,116,73,49,23,12,(.15,.58,.15)),
 (3,151,101,52,25,-8,(.18,.50,.13)),
 (4,183,72,42,21,25,(.21,.61,.18)),
 (5,112,124,45,22,-3,(.13,.48,.12)),
]
for lab,cx0,cy0,rx,ry,deg,col in specs:
    ang=np.deg2rad(deg)
    xr=(X-cx0)*np.cos(ang)+(Y-cy0)*np.sin(ang)
    yr=-(X-cx0)*np.sin(ang)+(Y-cy0)*np.cos(ang)
    m=(xr/rx)**2+(yr/ry)**2<=1
    label[m]=lab
    tex=rng.normal(0,.012,(Hm,Wm))
    for k,val in enumerate(col):
        multi[...,k][m]=np.clip(val+tex[m],0,1)
for lab,cx0,cy0,rx,ry,deg,col in specs:
    vis=label==lab
    ang=np.deg2rad(deg)
    xr=(X-cx0)*np.cos(ang)+(Y-cy0)*np.sin(ang)
    yr=-(X-cx0)*np.sin(ang)+(Y-cy0)*np.cos(ang)
    v=(np.abs(yr)<1.2)&(np.abs(xr)<rx*.8)&vis
    multi[...,0][v]=.28; multi[...,1][v]=.48; multi[...,2][v]=.16
multi=np.clip(np.round(multi*255),0,255).astype(np.uint8)
save_png(multi,IMG/"multi_leaf_rgb.png")
Image.fromarray(label).save(
    IMG/"multi_leaf_instances.tif",
    format="TIFF",compression="tiff_deflate")
rows=[]
for lab,*_ in specs:
    m=label==lab; ys,xs=np.where(m)
    rows.append(dict(
      label_id=lab,class_="leaf",visible_area_px=int(m.sum()),
      xmin=int(xs.min()),ymin=int(ys.min()),xmax=int(xs.max()+1),
      ymax=int(ys.max()+1),centroid_x=float(xs.mean()),
      centroid_y=float(ys.mean())))
pd.DataFrame(rows).rename(columns={"class_":"class"}).to_csv(
    TRUTH/"instance_truth.csv",index=False)

# Scale ---------------------------------------------------------------
Hs,Ws=192,256
s=np.zeros((Hs,Ws,3),dtype=np.uint8); s[:]=[238,236,230]
Y,X=np.mgrid[0:Hs,0:Ws]
m=((X-92)/63)**2+((Y-91)/38)**2<=1
s[...,0][m]=45;s[...,1][m]=142;s[...,2][m]=42
x1,x2,y=135,235,168
s[y-3:y+4,x1:x2+1,:]=25
s[y-10:y+11,x1-2:x1+3,:]=25
s[y-10:y+11,x2-2:x2+3,:]=25
save_png(s,IMG/"leaf_with_scale.png")
pd.DataFrame([dict(
 file="leaf_with_scale.png",x1=x1,y1=y,x2=x2,y2=y,
 pixel_distance=100.,known_distance=10.,unit="mm",
 units_per_pixel=.1,pixels_per_unit=10.)]).to_csv(
 TRUTH/"scale_truth.csv",index=False)

# RGB chart -----------------------------------------------------------
Hr,Wr=160,240
chart=Image.new("RGB",(Wr,Hr),(245,245,245)); draw=ImageDraw.Draw(chart)
vals=[
 ("red_ref",(210,55,55)),("green_ref",(60,175,80)),
 ("blue_ref",(65,100,215)),("yellow_ref",(235,190,55)),
 ("purple_ref",(145,80,180)),("gray_ref",(180,180,180))]
rows=[]; xs=[18,88,158]; ys=[18,88]; pw,ph=64,54
for i,(pid,rgb) in enumerate(vals):
    row=i//3; col=i%3;x0=xs[col];y0=ys[row]
    draw.rectangle((x0,y0,x0+pw-1,y0+ph-1),fill=rgb)
    rows.append(dict(
      patch_id=pid,xmin=x0,ymin=y0,xmax=x0+pw,ymax=y0+ph,
      center_x=x0+pw//2,center_y=y0+ph//2,
      R_byte=rgb[0],G_byte=rgb[1],B_byte=rgb[2],
      R_unit=rgb[0]/255,G_unit=rgb[1]/255,B_unit=rgb[2]/255))
chart.save(IMG/"rgb_reference_chart.png",format="PNG")
pd.DataFrame(rows).to_csv(TRUTH/"rgb_reference_values.csv",index=False)

# Tiny TIFF -----------------------------------------------------------
tiny=Image.fromarray(a).resize((96,80),Image.Resampling.BILINEAR)
canvas=Image.new("RGB",(96,96),(230,228,220));canvas.paste(tiny,(0,8))
canvas.save(IMG/"tiny_leaf.tif",format="TIFF",compression="tiff_deflate")

# Metadata and checksums ---------------------------------------------
roles={
 "leaf_rgb.png":"synthetic RGB leaf for file-I/O, indices, segmentation and morphology",
 "leaf_mask.png":"binary leaf ground truth; 0 background, 255 leaf",
 "lesion_mask.png":"binary lesion ground truth constrained to leaf",
 "leaf_gray.png":"lossless grayscale derivative of leaf_rgb.png",
 "canopy_rgb.png":"12-object synthetic canopy scene for detection/counting fixtures",
 "multi_leaf_rgb.png":"five visible overlapping leaves for instance workflows",
 "multi_leaf_instances.tif":"16-bit visible-instance label image; labels 0-5",
 "leaf_with_scale.png":"leaf plus exact 100-pixel scale bar representing 10 mm",
 "rgb_reference_chart.png":"six exact RGB reference patches",
 "tiny_leaf.tif":"small RGB TIFF for terra/spatial-raster I/O tests"}
meta=[]
for p in sorted(IMG.iterdir()):
    if p.name=="README.md": continue
    im=Image.open(p)
    meta.append(dict(
      file=p.name,role=roles[p.name],format=im.format,width=im.width,
      height=im.height,channels_or_bands=len(im.getbands()),
      lossless="TRUE",sha256=sha256(p)))
pd.DataFrame(meta).to_csv(TRUTH/"image_metadata.csv",index=False)
lines=[]
for p in sorted(list(IMG.iterdir())+list(TRUTH.iterdir())):
    if p.is_file() and p.name not in {"README.md","checksums_sha256.txt"}:
        lines.append(f"{sha256(p)}  {p.relative_to(ROOT).as_posix()}")
(TRUTH/"checksums_sha256.txt").write_text("\n".join(lines)+"\n")
print("Image fixtures regenerated.")
