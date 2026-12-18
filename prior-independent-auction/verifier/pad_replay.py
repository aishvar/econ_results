# Alternate replay with a wider non-arithmetic 16-ULP directed pad.
# Run in the extracted archive under Linux, CPU supports IEEE-754 binary64.
from pathlib import Path
from tempfile import TemporaryDirectory
import os, subprocess
orig="""inline R up(R a){return a+0x1p-51*fabs(a)+1.e-300;}
inline R dn(R a){return a-0x1p-51*fabs(a)-1.e-300;}"""
new="""#include <bit>
inline R up(R a){
  if(fabs(a)<1.e-300) return 2.e-300;
  return std::bit_cast<R>(std::bit_cast<uint64_t>(a)+(a>0?16:-16));
}
inline R dn(R a){return -up(-a);}
"""
with TemporaryDirectory() as d:
 for f in 'single local2 bpeak pen band'.split():
    s=Path(f+'.cpp').read_text()
    assert orig in s
    s=s.replace(orig,new)
    if f=='single': s=s.replace('size()/scale[i]','size()/(scale[i]*(1.+i*.071))').replace('size()/scale[j]','size()/(scale[j]*(1.+j*.071))')
    elif f=='local2': s=s.replace('.014,.14,.1','.012,.155,.088')
    elif f=='bpeak': s=s.replace('.5,.1,.15,1.5','.44,.11,.17,1.8')
    elif f=='pen': s=s.replace('16,64,256,1024','21,60,270,1030')
    elif f=='band':
        s=s.replace('.009,.15,.09,1.','.0091,.16,.10,1.1').replace('7,18,50,120','9,19,51,121').replace('j<12;j++','j<13;j++')
    src=Path(d)/str(f+'.cpp')
    src.write_text(s)
    exe=Path(d)/f
    env={**os.environ,'OMP_NUM_THREADS':'3'}
    subprocess.run(['g++','-O3','-std=c++20','-fopenmp','-ffp-contract=off','-frounding-math',str(src),'-o',str(exe)],check=True)
    subprocess.run([str(exe)],check=True,env=env)

