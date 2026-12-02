#!/usr/bin/env python3
from pathlib import Path
import sys,pickle,json,sympy as s
root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root/'regenerated/source'));import exact_scalar as a
with open(root/'diagnostic/physical_Cm1_compact.pkl','rb') as f:r=pickle.load(f)
x,z,xh,y,d=a.x,a.z,a.xh,a.y,a.d;w=r['variable'];aa=x-z;b=xh-z;t=2*x-xh-1
U=2*xh-z+1;A=(4*d-6)*t+1-z;Bp=x*(z+1)-z*z-2*z+1
W=x*(z+1)*(2*z-xh)+xh*(z*z+2*z-1)-z*(2*z*z+3*z-1)
Bq=10*x*xh-3*x*z+3*x-6*xh*xh+4*xh*z-8*xh-z*z+3*z-2
N=(z*U*A*a.eL*a.fK+t*(2*x*U-z*(4*xh-z+1))*a.eL*a.fL+2*z*(-2*d*t*U+Bq)*a.eL*a.fQ-z*(z+1)*A*a.eQ*a.fK+t*(z*(z+3)-2*x*(z+1))*a.eQ*a.fL+2*z*(z+1)*(2*d*t-5*x+3*xh-z+3)*a.eQ*a.fQ+2*t*(Bp*(a.L2-a.LQ)+W*(w-z)+z*aa*(z+1)*y)*a.ef)
manual_nr=x*(aa-1)*N-a.ef*z*b*t*(aa*aa+x-1)*r['Ds']
assert s.expand(manual_nr-r['numerator']*r['fraction_denominator'])==0
# Independently check the compact restricted residue transcribed into the report.
u,v=a.u,a.v;gK,eg,fg=s.symbols('gK eg fg',real=True)
loc={str(q):q for q in [u,v,x,z,a.delta,d,gK,eg,fg,a.K2,a.eK,a.fK,a.ef]};loc['I']=s.I
old=s.sympify((root/'diagnostic/Cm1.txt').read_text(),locals=loc)
DQ=2*x*v-a.K2+s.I*a.delta;D3=-2*(1-x)*v-a.K2+s.I*a.delta
manual=-(x-2*z)/(2*x*(x-z)**2*z**2*DQ*D3)*(x**3*a.eK*fg+((d-1)*(x-z)*z*(x-2)-x*x)*a.fK*eg+x**3*gK*a.ef/(x-1))
assert s.factor(old-manual)==0
out={'manual_tensor_table_equals_regenerated_coefficient':True,'restricted_residue_transcription_exact':True,'symbolic_equality':'exact in d, delta and all transverse invariants'}
(root/'diagnostic/tensor_form_check.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
