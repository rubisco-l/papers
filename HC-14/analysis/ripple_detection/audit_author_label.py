#!/usr/bin/env python3
"""Describe event label numbers and XML membership; no inference of numbering."""
import argparse,csv,re,json,hashlib,xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
SESSIONS=['Rat08-20130709','Rat08-20130710','Rat10-20140619','Rat10-20140620','Rat10-20140622','Rat11-20150321','Rat11-20150323','Rat11-20150325']
def main():
 p=argparse.ArgumentParser();p.add_argument('--data-root',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();out=[];inputs={}
 for s in SESSIONS:
  stem=a.data_root/s[:5]/s/s;evt=Path(str(stem)+'.rip.evt');xml=Path(str(stem)+'.xml');labels=Counter()
  for line in evt.read_text().splitlines():
   fields=line.split();assert len(fields)>=4;labels[(fields[1],fields[2],fields[3])]+=1
  numbers={int(x[2]) for x in labels if x[0]=='Ripple' and x[1] in ('start','peak','stop')};assert len(numbers)==1 and sum(labels.values())==sum(v for (x,y,z),v in labels.items() if x=='Ripple' and y in ('start','peak','stop'));num=numbers.pop();assert len({labels[('Ripple',key,str(num))] for key in ('start','peak','stop')})==1
  root=ET.parse(xml).getroot();groups=root.findall('./anatomicalDescription/channelGroups/group');channels={int(x.text):i+1 for i,g in enumerate(groups) for x in g.findall('./channel')};out.append({'session':s,'label_number':num,'label_start_count':labels[('Ripple','start',str(num))],'label_zero_based_group_hypothesis':channels.get(num,''),'label_minus_one_group_hypothesis':channels.get(num-1,''),'source':str(evt.resolve()),'anatomical_xml':str(xml.resolve()),'numbering_meaning':'unconfirmed; hypotheses only'});inputs[s]={str(x.resolve()):hashlib.sha256(x.read_bytes()).hexdigest() for x in [evt,xml]}
 with (a.output/'channel_label_audit.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
 (a.output/'channel_label_provenance.json').write_text(json.dumps({'input_sha256':inputs,'finding':'label constant in all start/peak/stop rows; channel numbering hypothesis unconfirmed','author_code':'PoissonRippleMod.m calls GetRippleChannel but implementation not located; not proof of label interpretation','code_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()},indent=2)+'\n')
if __name__=='__main__':main()
