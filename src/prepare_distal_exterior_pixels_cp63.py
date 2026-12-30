"""Frozen exact CP62 raw dark exterior strip and nearby paving controls."""
import pathlib,json,hashlib,numpy as np
from PIL import Image
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof'
REG={
'distal_basin':{'right_black_strip':([285,210,640,246],False),'left_black_patch':([0,159,48,184],False),'right_near_stone_control':([290,252,640,280],True),'left_near_stone_control':([0,196,70,238],True)},
'distal_basin_translate2m':{'right_black_strip':([285,195,640,234],False),'left_black_patch':([0,159,65,185],False),'right_near_stone_control':([290,242,640,270],True),'left_near_stone_control':([0,196,70,238],True)}}
out={}
for key,reg in REG.items():
 f=F/f'{key}_day_raw_candidate_cp62.png';a=np.asarray(Image.open(f).convert('RGB'));assert a.shape==(360,640,3);rows=[];counts={}
 for name,(b,control) in reg.items():
  x,y,u,v=b;m=a[y:v,x:u].mean(2);Y,X=np.where(m>150 if control else m<45);xy=np.c_[X+x,Y+y];step=max(1,int(np.ceil(len(xy)/128)))
  for xx,yy in xy[::step]:rows.append({'label':name,'pixel_xy':[int(xx),int(yy)],'raw_rgb8':a[yy,xx].tolist(),'control':control})
  counts[name]={'roi_xyxy':b,'qualifying_pixels':len(xy),'sample_step':step,'selected':len(xy[::step]),'predicate':'mean RGB8 >150' if control else 'mean RGB8 <45'}
 out[key]={'source_raw_sha256':hashlib.sha256(f.read_bytes()).hexdigest(),'counts':counts,'records':rows}
(R/'data/distal_exterior_pixels_cp63.json').write_text(json.dumps({'cameras':out,'scope':'Frozen low exterior strip and bright neighboring paving controls, raw pixels are appearance not geometry labels'},indent=2)+'\n')
print({k:r['counts']for k,r in out.items()})
