#!/usr/bin/env python3
import derive_endpoint_fast as eng
from derive_endpoint_fast import *
eng.DEPTH=2
if __name__=='__main__':
    tic=time.time();records=[]
    for si,(st,sd) in enumerate(source):
      for hi,(ht,hd) in enumerate(hard_A):
       coeffs=eng.fastcoeffs(st,ht,weights[si]);rr={'source':si,'hard':hi,'N':coeffs,'source_den':den_coeffs(sd),'hard_den':den_coeffs(hd)};records.append(rr)
       print(si,hi,'nonzero',[(j,s.count_ops(c)) for j,c in coeffs.items() if c!=0],'elapsed',round(time.time()-tic,2),flush=True)
       with open(OUT/'all16_leading_fresh.pkl','wb') as fh:pickle.dump(records,fh)
    with open(OUT/'all16_leading_fresh.txt','w') as fh:
     for rr in records:
      fh.write(f"SOURCE {rr['source']} HARD {rr['hard']}\nsource_den={rr['source_den']}\nhard_den={rr['hard_den']}\n")
      for j,c in rr['N'].items():fh.write(f"N_lam^{j}={c}\n")
    print('DONE',flush=True)
