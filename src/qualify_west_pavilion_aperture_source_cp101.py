"""CP101 independent same-side façade image-plane source gate.
Manual frozen aperture corner traces, first/last exterior corners define
homography separately in each image. Interior five bays are held validation;
no metric façade dimensions until actual building plan/native source.
"""
import pathlib,json,hashlib,numpy as np
from PIL import Image
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
Q=D/'west_pavilion_aperture_source_controls_cp101.json';J=json.load(open(Q));G=J['frozen_gate'];results=[]
names=['west_pavilion_nouhailler_2014_cp101.jpg','west_pavilion_eutouring_2016_cp101.jpg']
def homography(a,b):
 A=[];v=[]
 for (x,y),(u,w) in zip(a,b):
  A.extend([[x,y,1,0,0,0,-x*u,-y*u],[0,0,0,x,y,1,-x*w,-y*w]]);v.extend([u,w])
 h=np.append(np.linalg.solve(np.array(A),np.array(v)),1).reshape(3,3);return h
for r,name in zip(J['views'],names):
 p=R/'references'/name;im=Image.open(p);assert list(im.size)==r['native_preview_dimensions'] and p.stat().st_size<=500000
 C=np.array(r['approx_manual_opening_corners_tl_tr_br_bl'],float);assert C.shape==(7,4,2)
 train=np.array([C[0,0],C[-1,1],C[-1,2],C[0,3]])
 target=np.array([[0,0],[1,0],[1,1],[0,1]],float);H=homography(train,target)
 xy=np.column_stack([C.reshape(-1,2),np.ones(28)])@H.T;A=(xy[:,:2]/xy[:,2:]).reshape(7,4,2)
 ctr=A[:,:,0].mean(1);width=.5*((A[:,1,0]-A[:,0,0])+(A[:,2,0]-A[:,3,0]));pitch=(ctr[-1]-ctr[0])/6
 # Outer side edges are training controls. Middle five aperture centers
 # and top/bottom relative height only are independent held per image.
 expect=np.linspace(ctr[0],ctr[-1],7)
 ce=abs(ctr[1:6]-expect[1:6]);ze=abs(A[1:6,:,1]-np.array([0,0,1,1]))
 wr=width/pitch;assert pitch>0 and np.all(width>0)
 o={'source_id':r['id'],'preview_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'preview_bytes':p.stat().st_size,'homography_image_to_unit_aperture_band':H.tolist(),'actual_registered_opening_corners':A.tolist(),'held_center_pitch_error_p90':float(np.quantile(ce,.9)),'held_vertical_band_error_p90':float(np.quantile(ze,.9)),'normalized_centers':ctr.tolist(),'opening_width_over_outer_center_pitch':wr.tolist(),'held_median_width_to_pitch':float(np.median(wr[1:6]))}
 o['individual_source_gate']=o['held_center_pitch_error_p90']<=G['source_held_centers_uniform_pitch_error_p90_full_width_max'] and o['held_vertical_band_error_p90']<=G['source_held_height_band_error_p90_max'] and all(G['source_width_to_pitch_plausible_range'][0]<=v<=G['source_width_to_pitch_plausible_range'][1]for v in wr[1:6])
 results.append(o)
a,b=results;cd=np.abs(np.array(a['normalized_centers'][1:6])-np.array(b['normalized_centers'][1:6]));wd=np.abs(np.array(a['opening_width_over_outer_center_pitch'][1:6])-np.array(b['opening_width_over_outer_center_pitch'][1:6]));md=abs(a['held_median_width_to_pitch']-b['held_median_width_to_pitch'])
gate=all(r['individual_source_gate']for r in results)and md<=G['source_crossview_median_opening_width_to_pitch_abs_delta_max']and np.quantile(cd,.9)<=G['source_crossview_held_center_abs_delta_p90_full_width_max']and np.quantile(wd,.9)<=G['source_crossview_held_width_ratio_abs_delta_p90_max']
O={'source_controls_sha256':hashlib.sha256(Q.read_bytes()).hexdigest(),'source_views':results,'crossview_held_center_delta_p90_full_band':float(np.quantile(cd,.9)),'crossview_held_width_ratio_delta_p90':float(np.quantile(wd,.9)),'crossview_median_width_ratio_delta':md,'source_aperture_gate':bool(gate),'limits':'Approximate documentary manual pixel controls, separate source photographs/epochs; perspective unit-band registration, not survey or metric measured facade/recess. No source photo texture, artwork or copied ornament. Native actual identity and physical metric geometry separate.'}
(F/'west_pavilion_aperture_source_gate_cp101.json').write_text(json.dumps(O,indent=2)+'\n')
print('CP101 source gate',gate,[(r['source_id'],r['individual_source_gate'],r['held_center_pitch_error_p90'],r['held_vertical_band_error_p90'],r['held_median_width_to_pitch'])for r in results],O['crossview_held_center_delta_p90_full_band'],O['crossview_held_width_ratio_delta_p90'],md)
