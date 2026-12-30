"""Predeclared same-camera relative appearance (not a photo match)."""
import json,pathlib,argparse
from PIL import Image
import numpy as np
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
P=argparse.ArgumentParser();P.add_argument('--camera',choices=('palace_glazing_center','right_palace_roof_translate2m'),required=True);a=P.parse_args()
q=json.load(open(D/'palace_stone_actual_roi_cp58.json'))[a.camera];src=json.load(open(D/'palace_stone_material_cp58.json'));W=np.array([.2126,.7152,.0722])
def lin(a):return np.where(a<=.04045,a/12.92,((a+.055)/1.055)**2.4)
a0,b0=[np.asarray(Image.open(F/f'{a.camera}_day_raw_cp{i}.png').convert('RGB'))/255 for i in (57,58)];assert a0.shape==b0.shape==(360,640,3)
out={}
for k,(x0,y0,x1,y1) in q.items():
 u=a0[y0:y1,x0:x1];v=b0[y0:y1,x0:x1]
 p=[]; t=src['right_held_relative_rgb'];train=src['right_training_relative_rgb_medians']
 for r in(u,v):
  l=lin(r);m=np.median(l,axis=(0,1));ratio=m/m[1]
  ql=np.quantile(l@W,[.1,.5,.9]);p.append({'display_rgb_median':np.median(r,axis=(0,1)).tolist(),'linear_display_RGB_rel_green':ratio.tolist(),'linear_display_luma_p10_p50_p90':ql.tolist(),'right_photo_train_chroma_distance':float(np.linalg.norm(ratio-train)),'right_photo_held_chroma_distance':float(np.linalg.norm(ratio-t))})
 out[k]={'roi':[x0,y0,x1,y1],'pixels':u.shape[0]*u.shape[1],'cp57':p[0],'cp58':p[1],'mean_abs_display_rgb_delta':float(np.mean(abs(v-u)))}
O={'camera':a.camera,'regions':out,'whole_frame_mean_abs_display_rgb_delta':float(np.mean(abs(a0-b0))),'limits':'Display-referred RGB and fixed matched virtual camera; source pose not registered to render. Right source ratio is diagnostic only, not measured absolute reflectance. Controls can differ due to Monte Carlo noise or changed bounce. Inspect source-neutral material, no artificial high-contrast grain or loss of architectural relief.'}
(F/f'cp58_actual_comparison_{a.camera}.json').write_text(json.dumps(O,indent=2)+'\n')
print(json.dumps(O,indent=2))
