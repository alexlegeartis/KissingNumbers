#!/usr/bin/env python3
"""Exact replay of the 67D and 68D atlas replacements."""
import io
import sys
from contextlib import redirect_stdout
from pathlib import Path
from hashlib import sha256
import json
from subprocess import run

assert __debug__
P = Path(__file__).resolve().parent
root = P.parents[2]
package = P.parent/'dim68-row89-reinsertion'
prior = P.parent/'dim66-68-dg-rephased-banks'
def pin(path, expected):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == expected, path
    return data.decode()
src = pin(package/'verify.py','b5bf8d721cb7657bc590469ccbc0ab8fc69d899917a2f36fd921b7c9d05fdb60')
inc = pin(package/'insertion.inc','d2f20942619fd5e0f4eaff9a4f01b58884fc2e3f264dcc1e5792e2ac230fd7c9')
claim68 = json.loads(pin(package/'claims.json','280ad8b8726b36602139b0c4cf2cd7e4326c2bd9cfc5148faae485e92b7f9223'))
claim67 = json.loads(pin(prior/'claims.json','432a1be095aca0769321f6a5da8501313bf43c70d26e70d164669a9b83500f39'))
run(['node',str(P/'geometry.cjs'),str(root)],check=True)
prefix = src.split("    (T/'insertion.inc').write_bytes", 1)[0]
assert len(prefix) < len(src)
prefix = prefix.replace('Path(__file__).resolve().parent', 'PACKAGE')
anchor = inc.index(' {\n // Independent angular')
start = inc.index(' vector<V> translates')
inc = inc[:anchor] + inc[start:]
loop = inc.index(' for(int m,k,g,a;lf>>m>>k>>g>>a;at++){')
hyp = inc.index('  U hyp=0;',loop)
inc = inc[:loop] + (
''' vector<array<int,3>> panel={
PANEL
 };
 for(int m,k,g,a;lf>>m>>k>>g>>a;at++){
  for(auto item:panel)if(item[0]==at){g=item[1];unsigned wanted=item[2];
''') + inc[hyp:] + '\n }\n'
inc = inc.replace('   auto &b=B[bank];U I=b.b&hyp;',
                  '   auto &b=B[bank];if(b.t >= (1u<<EXTRA))continue; U I=b.b&hyp;')
inc = inc.replace('    auto ht=tails[tail];',
                  '    if(!(wanted & (1u<<tail)))continue; auto ht=tails[tail];')
inc = inc.replace('cout<<"CLASH "<<at<<" "<<tail',
                  'cout<<"CLASH "<<at<<" "<<g<<" "<<tail')
assert 'EXTRA' in inc and 'PANEL' in inc and '<<g<<" "<<tail' in inc

# Values are sorted by literal atlas row and its 16-bit phase label.
N67 = {(38,4650):range(6)}
N68 = {(h,686):range(24) for h in (72,73)}
CONTROL = {3492,10263,10678,24486,25856,26583}

def run_panel(dim, panel):
    data = ',\n'.join('{%d,%d,%d}'%(h,c,sum(1<<j for j in js))
                     for (h,c),js in panel.items())
    patch = inc.replace('PANEL',data).replace('EXTRA',str(dim-64))
    new = (
       prefix.replace("['68']))\n    (T/'donors68.txt')",
                      "['%d']))\n    (T/'donors68.txt')"%dim)
       + "\n    (T/'insertion.inc').write_text(PATCH)\n"
       + "    run(['g++','-O3','-march=native','-mbmi2','-std=c++20',str(T/'scan.cpp'),'-o',str(T/'scan')],check=True)\n"
       + "    print(check_output([str(T/'scan')],cwd=T,text=True),end='')\n")
    assert "['%d']))\n    (T/'donors68.txt')"%dim in new
    buf=io.StringIO()
    with redirect_stdout(buf):
        exec(compile(new,'atlas-generated','exec'),dict(PACKAGE=package,PATCH=patch))
    clash={(h,c,j):set() for (h,c),js in panel.items() for j in js}
    for l in buf.getvalue().splitlines():
        if l.startswith('CLASH '):
            _,h,c,j,p,b=l.split()
            h,c,j,p,b=map(int,(h,c,j,p,b))
            assert j==p
            clash[h,c,j].add(b)
    return clash


result = {}
A = run_panel(68,N68|{(89,138):range(24)})
assert all(A[89,138,j]==CONTROL for j in range(24))
assert set().union(*(A[h,686,j] for h in (72,73) for j in range(24))) <= CONTROL
result['68'] = claim68['lower_bounds']['68'] + (48-24)*2048
A = run_panel(67,N67)
assert set().union(*A.values()) == {34391,36283}
result['67'] = claim67['lower_bounds']['67'] + (6-2-2)*2048
assert result == {'67':454420744,'68':486115098}
assert {'status':'PASS','lower_bounds':result} == json.loads((P/'claims.json').read_text())
print('PASS',result)
