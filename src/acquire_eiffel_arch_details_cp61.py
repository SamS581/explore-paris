"""Bounded individual ETH public-domain IIIF Plate XI images. No full PDF."""
import pathlib,urllib.request,hashlib
from PIL import Image
R=pathlib.Path(__file__).resolve().parents[1];P=R/'references';base='https://www.e-rara.ch/i3f/v20/8976372'
S=[('eiffel_1900_plate_XI_cp61.jpg','full','2200,','7b3b95ed60efadd6621fac5589a7a68c16125bcbff21ad6159e7affe964557d9',(2200,1680)),('eiffel_1900_plate_XI_fig14_18_cp61.jpg','4050,900,2120,2350','1100,','cafa99536abbfc56adef86a2c5d7eb184ab6c7b34571ee9cea7e604500bffa6d',(1100,1219)),('eiffel_1900_plate_XI_fig1_2_cp61.jpg','650,870,2450,1350','1500,','fd71d43b95770051e5ebeb2b134221ab24c60434735c38694bcc7ce35aea3180',(1500,827)),('eiffel_1900_plate_XI_fig19_25_cp61.jpg','6050,900,2600,2500','1300,','dba2d8a798e0d5a8964f8becd7d48949e5433a3488227c1c6486b9f13900e1c3',(1300,1250))]
for file,region,size,sha,wh in S:
 p=P/file;u=f'{base}/{region}/{size}/0/default.jpg'
 if not p.exists():
  with urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'ExploreParis source reference/1.0'}),timeout=30)as r:b=r.read(5_000_000)
  assert len(b)<5_000_000 and hashlib.sha256(b).hexdigest()==sha;p.write_bytes(b)
 assert hashlib.sha256(p.read_bytes()).hexdigest()==sha and Image.open(p).size==wh
 print(file,p.stat().st_size)
