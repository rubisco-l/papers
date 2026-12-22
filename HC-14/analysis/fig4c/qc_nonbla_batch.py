#!/usr/bin/env python3
"""Sample candidate noise-channel quality at three windows per sleep epoch."""
import argparse,csv,json,xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
from scipy.signal import butter,sosfiltfilt

def read(p):
 with p.open(newline='') as f:return list(csv.DictReader(f))
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--run',required=True,type=Path);ap.add_argument('--data-root',required=True,type=Path);ap.add_argument('--prior22',required=True,type=Path);a=ap.parse_args();manifest=read(a.run/'control_manifest.csv');manifest.append({'session':'Rat10-20140622','control_channel0':'33','putative_structure':'CeCM','reference_dir':str(a.prior22)});results=[]
 for row in manifest:
  name=row['session'];d=a.data_root/name[:5]/name;root=ET.parse(d/(name+'.xml')).getroot();nch=int(root.findtext('./acquisitionSystem/nChannels'));fs=1250;data=np.memmap(d/(name+'.lfp'),mode='r',dtype='<i2').reshape(-1,nch)
  ref=Path(row['reference_dir']);p=ref/'detector_parameters.json';meta=json.loads(p.read_text());
  if 'intervals' not in meta:meta=json.loads((Path(meta['reference_dir'])/'detector_parameters.json').read_text())
  control=int(row['control_channel0']);sos=butter(3,[100,200],btype='bandpass',fs=fs,output='sos')
  for ep,(start,end) in enumerate(meta['intervals'],1):
   for t in np.linspace(start+60,end-60,3):
    k=round(t*fs);raw=np.asarray(data[k-15*fs:k+15*fs,control],dtype=float);filtered=sosfiltfilt(sos,raw);results.append({'session':name,'epoch':ep,'center_s':t,'control_channel0':control,'structure':row['putative_structure'],'raw_sd_adc':float(raw.std()),'raw_ptp_adc':float(np.ptp(raw)),'ripple_rms_adc':float(np.sqrt(np.mean(filtered**2))),'clipped_samples':int(np.sum(np.abs(raw)>=32767))})
  del data
 with (a.run/'sampled_control_qc.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=results[0]);w.writeheader();w.writerows(results)
 for name in sorted(set(r['session'] for r in results)):
  z=[r for r in results if r['session']==name];print(name,'windows',len(z),'raw_sd median',round(float(np.median([r['raw_sd_adc'] for r in z])),1),'ripple_rms median',round(float(np.median([r['ripple_rms_adc'] for r in z])),1),'clipped',sum(r['clipped_samples'] for r in z))
if __name__=='__main__':main()
