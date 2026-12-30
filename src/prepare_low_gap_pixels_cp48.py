"""Freeze exact raw CP47 residual wall/foreground dark pixel samples.
No scene computation: raw pixel selection only; bright controls nearby.
"""
import json,pathlib,hashlib,numpy as np
from PIL import Image
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof'
REG={
 'palace_glazing_center':{
  'left_residual_top':([120,205,153,224],False),
  'right_wall_base':([354,216,383,230],False),
  'wall_stone_control':([351,193,378,213],True),
  'walkway_control':([320,300,378,328],True),
 },
 'right_palace_roof_translate2m':{
  'right_wall_base_triangle':([169,270,222,294],False),
  'right_wall_base_stone_control':([169,244,220,270],True),
  'foreground_ground_crack':([81,333,282,348],False),
  'foreground_ground_control':([85,313,264,331],True),
  'near_step_ground_crack':([280,312,485,330],False),
  'near_step_ground_control':([280,294,465,310],True)
 }}
out={}
for k,regions in REG.items():
 f=F/f'{k}_day_raw_cp47.png';a=np.array(Image.open(f).convert('RGB')).astype(float);assert a.shape==(360,640,3);rows=[];counts={}
 for n,(b,control)in regions.items():
  x,y,u,v=b;M=a[y:v,x:u].mean(2);Y,X=np.where(M>150 if control else M<65);xy=np.c_[X+x,Y+y]
  # deterministic full-area sample cap each ROI, independent of eventual source geometry
  step=max(1,int(np.ceil(len(xy)/150)));p=xy[::step]
  for xx,yy in p:rows.append({'label':n,'pixel_xy':[int(xx),int(yy)],'prior_rgb8':a[yy,xx].astype(int).tolist(),'control':control})
  counts[n]={'roi_xyxy':b,'selected':len(p),'qualifying_pixels':len(xy),'sample_step':step,'criterion':'mean RGB8 >150'if control else'mean RGB8 <65'}
 out[k]={'source_raw_sha256':hashlib.sha256(f.read_bytes()).hexdigest(),'counts':counts,'records':rows}
(R/'data/low_gap_pixels_cp48.json').write_text(json.dumps({'source':'exact CP47 raw matched wide and new translated native actual; fixed residual low-gap ROIs, not path-tracing attribution','cameras':out},indent=2)+'\n')
print({k:v['counts']for k,v in out.items()})
