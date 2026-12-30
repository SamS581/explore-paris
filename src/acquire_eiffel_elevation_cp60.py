"""Bounded reproducible original plan acquisition, PD Mark 1.0."""
import pathlib,urllib.request,hashlib
R=pathlib.Path(__file__).resolve().parents[1];p=R/'references/eiffel_1887_elevation_cp60_pd.jpg'
u='https://upload.wikimedia.org/wikipedia/commons/f/ff/Eiffel_Tower_plans_01.jpg'
if not p.exists():
 with urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'ExploreParis geometry research/1.0'}),timeout=30)as r:d=r.read(6_000_000)
 assert len(d)<6_000_000 and hashlib.sha1(d).hexdigest()=='793fc480ba3a0d1ca2d22dcbc5e56b435061fa09'
 p.write_bytes(d)
assert hashlib.sha256(p.read_bytes()).hexdigest()=='e72c1bbb552d23b7d4089e745dfc5baa1904b667b5301f1697cea58488834082'
print('verified',p.stat().st_size)
