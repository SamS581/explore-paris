"""Fetch independently licensed historical daytime reference images for annotations only.
No source photo pixels are incorporated into any scene material or render."""
import json,pathlib,urllib.request,hashlib
ROOT=pathlib.Path(__file__).resolve().parents[1];D=ROOT/'references';D.mkdir(exist_ok=True)
P=[('svendsen_2001_cc_by_sa_3.jpg','https://upload.wikimedia.org/wikipedia/commons/f/f3/Eiffel_Tower_from_Place_du_Trocad%C3%A9ro.jpg','d4f28c42a80c053963fb5dd34a3c6418eea573fe5ff9a6b4d6e4d09265a90bc7'),('schomburg_2005_cc_by_sa_3.jpg','https://upload.wikimedia.org/wikipedia/commons/e/e8/Eiffel_trocadero_i.jpg','92dec7f69f577b1537d33806753e0a5416f5134dfba68ceea7f0736bd6b3c8e3'),('discoa340_2022_cc_by_sa_4_preview.jpg','https://thumb.wikimedia.org/wikipedia/commons/thumb/4/42/Eiffel_Tower_seen_from_Trocad%C3%A9ro_Gardens.jpg/960px-Eiffel_Tower_seen_from_Trocad%C3%A9ro_Gardens.jpg','fd510ec75f5fb1e870940936d3094db8e32cdeb780b2c0de3d3c1af51efd4b81')]
for name,url,sha in P:
 p=D/name
 if not p.exists():
  req=urllib.request.Request(url,headers={'User-Agent':'ExploreParis/0.2 source reference'});
  with urllib.request.urlopen(req,timeout=30)as r:p.write_bytes(r.read())
 assert hashlib.sha256(p.read_bytes()).hexdigest()==sha,(name,'source revision mismatch')
 print(name,'verified')
