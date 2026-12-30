"""Overlay actual CP66 corrected first-hit locations on existing independent IGN epochs."""
import pathlib,json,numpy as np
from PIL import Image,ImageDraw
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';J=json.load(open(F/'scene_audit_distal_basin_cp66.json'));out={}
for year in ['2017','2016-2020','2021-2023']:
 im=Image.open(F/f'cp63_exterior_{year}_registered.jpg') if (F/f'cp63_exterior_{year}_registered.jpg').exists() else None
 assert im
 a=np.array(im);d=ImageDraw.Draw(im);rows=[]
 for r in J['actual_records']:
  s,c=T.station(r['actual_xyz'][:2]);x=(c+10)*14;y=(s-178)*14
  if not (0<=x<im.width and 0<=y<im.height):continue
  col=(0,255,0)if r['control']else(255,30,10);d.ellipse((x-1,y-1,x+1,y+1),fill=col)
  rows.append({'camera':r['camera'],'label':r['label'],'control':r['control'],'station_cross_m':[s,c],'actual_face':r['actual_face'],'epoch_median_rgb8':np.median(a[max(0,int(y)-2):int(y)+3,max(0,int(x)-2):int(x)+3],axis=(0,1)).tolist()})
 for s in range(180,213,5):
  y=(s-178)*14;d.line((0,y,574,y),fill='#eee');d.text((3,y),str(s),fill='white',stroke_width=1,stroke_fill='black')
 for c in range(-10,31,5):
  x=(c+10)*14;d.line((x,0,x,490),fill='#eee');d.text((x,0),str(c),fill='white',stroke_width=1,stroke_fill='black')
 im.save(F/f'cp67_corrected_lawn_{year}_actual_rays.jpg',quality=95);out[year]=rows
(F/'corrected_lawn_actual_source_points_cp67.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
