"""Recover repeated inner-wing facade segment pitches from pinned OSM footprint.
Observed photos indicate tall single glazed bays, not CP2's generic 3.2m floor
rows. No pixels copied. This is an OSM edge-based envelope check, not survey.
"""
import gzip,json,math,pathlib,statistics
import terrace_cp2 as t
ROOT=pathlib.Path(__file__).resolve().parents[1]
G=json.load(gzip.open(ROOT/'data/osm_extract_odbl.json.gz','rt'))
rows=[]
for f in G['buildings']:
 if f['name']!='Palais de Chaillot':continue
 c=[];p=f['ring_m']
 for a,b in zip(p,p[1:]+p[:1]):
  m=((a[0]+b[0])/2,(a[1]+b[1])/2);s,q=t.station(m);ds=t.station(b)[0]-t.station(a)[0];L=math.dist(a,b)
  if abs(q)<35 and -85<s<-40 and 3<L<5 and abs(ds/L)>.9:c.append((s,L))
 c.sort();pitch=[b[0]-a[0]for a,b in zip(c,c[1:])]
 rows.append({'mapped_footprint':f['source'],'centers_and_straight_edge_lengths_m':c,'median_pitch_m':statistics.median(pitch),'median_flat_span_m':statistics.median([q[1]for q in c]),'modeled_recess_width_m':min(2.6,.63*statistics.median([q[1]for q in c]))})
assert len(rows)==2 and all(5.2<r['median_pitch_m']<5.5 for r in rows)
result={'basis':'ODbL map boundary segment geometry, not measured facade face or survey; only mapped interior axial rhythmic strip included','references':[{'file':'L’escalier du Trocadero, Paris 2013.jpg','author':'Jean-François Gornet','license':'CC BY-SA 2.0','url':'https://commons.wikimedia.org/wiki/File:L%27escalier_du_Trocadero,_Paris_2013.jpg','use':'visually observed tall rectangular glazing and plain stone jambs in separate viewpoint; no pixels reused'},{'file':'Palais de Chaillot in July 2022.jpg','author':'DiscoA340','license':'CC BY-SA 4.0','url':'https://commons.wikimedia.org/wiki/File:Palais_de_Chaillot_in_July_2022.jpg','use':'general wing appearance context; no pixels reused'}],'strips':rows,'limits':'A projected prominent OSM footprint edge is not evidence of exact bay aperture width, roof detail, copyrighted ornament, or survey-grade step height.'}
p=ROOT/'proof/palace_bay_spacing_cp3.json';p.write_text(json.dumps(result,indent=2)+'\n')
print([(r['mapped_footprint'],round(r['median_pitch_m'],3),round(r['modeled_recess_width_m'],3))for r in rows])
