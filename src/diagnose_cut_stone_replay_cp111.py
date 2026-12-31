"""CP111 read-only exact replay serialization diagnosis after original
baseline assertion error. No material change/native render or gate weakening."""
import pathlib,json,gzip,hashlib,collections
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def blob(p):
 q=p.read_bytes();return hashlib.sha1(b'blob '+str(len(q)).encode()+b'\0'+q).hexdigest()
p=F/'upper_parvis_cut_stone_native_preflight_cp111.json.gz';assert sha(p)=='ba554c409c64ca63831366e9a15c69b918d5a563868ac8d23b01950ab7fcda4f';J=json.load(gzip.open(p))
rp=R/'src/audit_upper_parvis_cut_stone_cp111.py';assert blob(rp)=='c4b34fc79c77982ed3d7afde1d1b8abbbce746db';s=rp.read_text();marker="with gzip.open(F/'upper_parvis_cut_stone_native_preflight_cp111.json.gz','wt')";assert s.count(marker)==1
E={'__file__':str(rp),'__name__':'__main__'};exec(compile(s[:s.index(marker)],str(rp),'exec'),E);A=E['O']
def canonical(x):return json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False)
a=canonical(A);b=canonical(J);type_diffs=[];val_diffs=[];tc=collections.Counter();vc=collections.Counter()
def visit(x,y,path='$'):
 if type(x)!=type(y):
  tc[f'{type(x).__name__}->{type(y).__name__}']+=1
  if len(type_diffs)<50:type_diffs.append({'path':path,'actual_type':type(x).__name__,'archive_type':type(y).__name__,'actual_repr':repr(x)[:200],'archive_repr':repr(y)[:200]})
 if isinstance(x,dict)and isinstance(y,dict):
  if set(x)!=set(y):vc['dict keys']+=1;val_diffs.append({'path':path,'actual_only':sorted(set(x)-set(y)),'archive_only':sorted(set(y)-set(x))})
  for k in set(x)&set(y):visit(x[k],y[k],path+'.'+str(k))
 elif isinstance(x,(tuple,list))and isinstance(y,(tuple,list)):
  if len(x)!=len(y):vc['sequence length']+=1;val_diffs.append({'path':path,'actual_len':len(x),'archive_len':len(y)})
  for i,(i0,i1)in enumerate(zip(x,y)):visit(i0,i1,path+f'[{i}]')
 elif x!=y:
  vc['value']+=1
  if len(val_diffs)<50:val_diffs.append({'path':path,'actual':repr(x)[:200],'archive':repr(y)[:200]})
visit(A,J)
O={'source_exact_preflight_sha256':sha(p),'direct_python_equal':A==J,'canonical_JSON_exact_equal':a==b,'actual_canonical_sha256':hashlib.sha256(a.encode()).hexdigest(),'archive_canonical_sha256':hashlib.sha256(b.encode()).hexdigest(),'type_difference_counts':dict(tc),'type_difference_examples':type_diffs,'semantic_difference_counts':dict(vc),'semantic_difference_examples':val_diffs[:50],'limits':'No source/scene changes; original exact CP111 preflight replay and all gates unchanged. Canonical exact equality serializes tuples/lists as same JSON arrays; this is diagnostic, not render authorization or tolerance change.'}
(F/'upper_parvis_cut_stone_replay_serialization_cp111.json').write_text(json.dumps(O,indent=2)+'\n')
print(json.dumps(O,indent=2),flush=True)
