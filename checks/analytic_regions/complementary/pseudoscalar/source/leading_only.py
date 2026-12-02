#!/usr/bin/env python3
import derive_endpoint_fast as eng
from derive_endpoint_fast import *
eng.DEPTH=2
if __name__=='__main__':
    tic=time.time();records=[]
    for si,(st,sd) in enumerate(source):
      ht,hd=hard_A[2]
      coeffs=eng.fastcoeffs(st,ht,weights[si]);rr={'source':si,'hard':2,'N':coeffs,'source_den':den_coeffs(sd),'hard_den':den_coeffs(hd)};records.append(rr)
      print(si,'N2=',coeffs.get(2),'elapsed',round(time.time()-tic,2),flush=True)
      with open(OUT/'leading_hard23_fresh.pkl','wb') as fh:pickle.dump(records,fh)
    print('DONE',flush=True)
