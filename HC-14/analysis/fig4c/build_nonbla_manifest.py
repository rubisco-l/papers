#!/usr/bin/env python3
"""Validate author anatomy and construct candidate control channels."""
import argparse,csv,datetime,hashlib,json,xml.etree.ElementTree as ET,zipfile
from pathlib import Path
from scipy.io import loadmat

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--info-root',required=True,type=Path);ap.add_argument('--batch',required=True,type=Path);ap.add_argument('--pilot',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);a=ap.parse_args();a.output.mkdir(parents=True,exist_ok=False)
 root=a.info_root;ods=root/'Rat08-Info/StructureMapping.ods';ns={'t':'urn:oasis:names:tc:opendocument:xmlns:table:1.0'};T='{'+ns['t']+'}'
 with zipfile.ZipFile(ods) as z:r=ET.fromstring(z.read('content.xml'))
 tab=next(t for t in r.findall('.//t:table',ns) if t.get(T+'name')=='All');rr=tab.findall('t:table-row',ns)
 def cells(row):
  result=[]
  for x in row:
   if not x.tag.endswith('table-cell'):continue
   v=''.join(x.itertext()).strip();n=int(x.get(T+'number-columns-repeated','1'));result.extend([v]*min(n,100))
   if len(result)>=56:break
  return result
 header=cells(rr[0]);assert header[54]=='20';rat08=loadmat(root/'Rat08-Info/ShankChannels.mat')['shankchannels'];rat10=loadmat(root/'Rat10-Info/ShankChannels.mat')['shankchannels']; bla08={(int(r['session']),int(r['shank'])) for r in csv.DictReader((Path(__file__).parent.parent/'fig2c_batch/rat08_bla_shanks.csv').open())}
 maps={s:loadmat(root/f'Rat10-Info/Structures/{s}.mat')[s] for s in ('CeCM','BLA','Hpc')};sessions=[(8,1,'Rat08-20130708',a.pilot),(8,2,'Rat08-20130709',a.batch/'Rat08-20130709'),(8,3,'Rat08-20130710',a.batch/'Rat08-20130710'),(10,1,'Rat10-20140619',a.batch/'Rat10-20140619'),(10,2,'Rat10-20140620',a.batch/'Rat10-20140620')];rows=[]
 for rat,idx,name,ref in sessions:
  if rat==8:
   cell=cells(rr[idx]);date=datetime.datetime.strptime(name[6:],'%Y%m%d').strftime('%d/%m/%y');assert cell[46]==date;region=cell[54];assert region in ('Cx','DEn');shank=20;assert (idx,shank) not in bla08 and shank not in range(1,5);channel=int(rat08[rat08[:,0]==shank,1][0]);source=f'Rat08-Info/StructureMapping.ods, All row {idx+1}, column 55, header shank 20'
  else:
   lst=[Path(x.strip()).name for x in (root/'Rat10-Info/Rat10-SessionList').read_text().splitlines() if x.strip()];assert lst[idx-1]==name
   shank=1;region='CeCM';assert any((maps['CeCM'][:,0]==idx)&(maps['CeCM'][:,1]==shank));assert not any((maps['BLA'][:,0]==idx)&(maps['BLA'][:,1]==shank));assert not any((maps['Hpc'][:,0]==idx)&(maps['Hpc'][:,1]==shank));channel=int(rat10[rat10[:,0]==shank,1][0]);source='Rat10-Info/Structures/CeCM.mat'
  meta=json.loads((ref/'detector_parameters.json').read_text());assert meta['session']==name and meta['selected_channel0']!=channel
  rows.append(dict(session=name,rat=rat,session_index=idx,control_shank=shank,control_channel0=channel,putative_structure=region,mapping_source=source,reference_dir=str(ref.resolve())))
 with (a.output/'control_manifest.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
 paths=[ods,root/'Rat08-Info/ShankChannels.mat',root/'Rat10-Info/ShankChannels.mat',root/'Rat10-Info/Rat10-SessionList',Path(__file__).parent.parent/'fig2c_batch/rat08_bla_shanks.csv',*[root/f'Rat10-Info/Structures/{s}.mat' for s in ('CeCM','BLA','Hpc')]]
 (a.output/'mapping_provenance.json').write_text(json.dumps({'files_sha256':{str(p.resolve()):sha(p) for p in paths},'rat08_note':'Author ODS All tab shank20; Cx is broad cortex label, DEn is dorsal entorhinal cortex; inferred as putative only','rat10_note':'CeCM central/medial amygdala; non-BLA but still amygdala','channel_note':'one representative channel per author ShankChannels, quality not prevalidated'},indent=2)+'\n');print(json.dumps(rows,indent=2))
if __name__=='__main__':main()
