"""Freeze actual CP42 wider dark region and adjacent controls for scene audit."""
import pathlib,json,numpy as np
from PIL import Image
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data'
im=np.array(Image.open(F/'palace_glazing_center_day_raw_cp42.png').convert('RGB'));assert im.shape==(360,640,3)
roi={'left_dark':[158,192,230,225],'right_dark':[348,184,420,225],'central_control':[226,190,344,225]}
rows=[]
for label,(x,y,X,Y)in roi.items():
 for v in range(y,Y,3):
  for u in range(x,X,3):
   col=list(map(int,im[v,u]));lum=float(np.mean(col));permit=lum<65 if 'dark'in label else lum>150
   if permit:rows.append({'label':label,'pixel_xy':[u,v],'actual_rgb8':col,'mean_rgb8':lum})
print({q:sum(r['label']==q for r in rows)for q in roi})
assert sum('dark'in q['label']for q in rows)>40
(D/'palace_void_pixels_cp45.json').write_text(json.dumps({'camera':'palace_glazing_center','source_actual':'palace_glazing_center_day_raw_cp42.png','rois_xyxy':roi,'selection':'fixed 3px grid with observed raw meanRGB8<65 dark or >150 control','records':rows},indent=2)+'\n')
