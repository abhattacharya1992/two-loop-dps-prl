#!/usr/bin/env python3
"""Syntax/layout compilation with all generated TeX state confined here."""
from pathlib import Path
import json
import os
import re
import subprocess

HERE=Path(__file__).resolve().parent
TMP=HERE/'tex_tmp'
TMP.mkdir(exist_ok=True)
env=os.environ.copy()
roots=[Path('/usr/share/texlive/texmf-dist'),Path('/usr/share/texmf')]
for key,sub in [('TEXINPUTS','tex'),('TFMFONTS','fonts/tfm'),('T1FONTS','fonts/type1'),('TEXFONTMAPS','fonts/map'),('ENCFONTS','fonts/enc'),('VFFONTS','fonts/vf')]:
    env[key]=':'.join(str(p/sub)+'//' for p in roots)+':'
for key in ['TEXMFVAR','TEXMFCONFIG','TEXMFCACHE']:
    env[key]=str(TMP/key.lower())
    Path(env[key]).mkdir(exist_ok=True)
fmt=TMP/'pdflatex.fmt'
if not fmt.exists():
    ini=roots[0]/'tex/latex/tex-ini-files/pdflatex.ini'
    p=subprocess.run(['pdftex','-ini','-etex','-interaction=nonstopmode','-halt-on-error','-jobname=pdflatex',str(ini)],cwd=TMP,env=env,capture_output=True,text=True)
    (TMP/'format.log').write_text(p.stdout+'\n'+p.stderr)
    assert p.returncode==0, 'Private format failed; see tex_tmp/format.log'
prefix=r'\pdfmapfile{+lm.map}\pdfmapfile{+cm.map}\pdfmapfile{+symbols.map}\pdfmapfile{+rsfs.map}\input{convention_record.tex}'
for idx in [1,2]:
    p=subprocess.run(['pdftex','-fmt='+str(fmt),'-jobname=convention_record','-interaction=nonstopmode','-halt-on-error',prefix],cwd=HERE,env=env,capture_output=True,text=True)
    (TMP/f'pass_{idx}.log').write_text(p.stdout+'\n'+p.stderr)
    assert p.returncode==0, f'TeX pass {idx} failed; inspect tex_tmp/pass_{idx}.log'
log=(HERE/'convention_record.log').read_text()
result={'compiled':True,'undefined_references':bool(re.search('undefined references|Reference .* undefined',log)),
        'overfull_boxes':re.findall(r'Overfull \\[hv]box.*',log),
        'pdf_bytes':(HERE/'convention_record.pdf').stat().st_size,
        'scope':'Internal compilation check; source/JSON and new algebra are the requested deliverables.'}
(HERE/'convention_record_build.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
