from derive_endpoint import *
rr=pickle.load(open(OUT/'wilson_endpoint_fresh.pkl','rb'))
ss={bareK:eK,bareL:eL,bareQ:eQ,barfK:fK,barfL:fL,barfQ:fQ,baref:ef}
answers=[]
for si in range(4):
 coeff=s.Integer(0)
 for rec in rr:
  if rec['source']!=si:continue
  wp=min(rec['wilson_den']);sp=min(rec['source_den']);np=wp+sp-2
  # lambda^-12 after five external lambda² denominators; n−sp−wp−10=−12.
  if np in rec['N']:
   coeff+=rec['N'][np]/rec['wilson_den'][wp]
 coeff=s.factor(coeff)
 answers.append({'source':si,'coefficient':coeff,'physical':s.factor(coeff.xreplace(ss))})
 print('source',si,'raw',coeff,flush=True)
 print('source',si,'physical',s.factor(coeff.xreplace(ss)),flush=True)
with open(OUT/'wilson_LP_fresh.pkl','wb') as fh:pickle.dump(answers,fh)
with open(OUT/'wilson_LP_fresh.txt','w') as fh:
 for rec in answers:
  fh.write(f"SOURCE {rec['source']}\n{rec['coefficient']}\nphysical={rec['physical']}\n\n")
