"""Generate the bounded existence index from factual source entries and explicit rules.
The data are reported evidence, not an exhaustive proof or priority certification."""
import csv, json, math
from pathlib import Path
P=Path(__file__).parent
def primes(x):
 p=2; ans=[]
 while p*p<=x:
  if x%p==0:
   ans.append(p)
   while x%p==0:x//=p
  p+=1
 if x>1:ans.append(x)
 return ans
def pp(x):return len(primes(x))==1
def prime(x):return primes(x)==[x]
def weight(n,k):
 a=[True]+[False]*n
 for i in range(1,n+1):a[i]=any(i>=p and a[i-p] for p in primes(k))
 return a[n]
S={
'AALTO-BH':('Lampio, Östergård and Szöllősi — Butson Home table (updated 23 Nov 2026)','https://wiki.aalto.fi/spaces/Butson/pages/120482304/Matrices%2Bup%2Bto%2Bmonomial%2Bequivalence'),
'LAMP-GH':('Lampio (2015), Classification of difference matrices and complex Hadamard matrices, Table 3.1','https://urn.fi/URN:ISBN:978-952-60-6471-0'),
'LAM-LEUNG':('Lam and Leung (2000), On vanishing sums of roots of unity, Theorem 5.2','https://arxiv.org/abs/math/9511209'),
'EGAN-2026':('Egan, Kotsireas, London and Ó Catháin (2026), Recent progress in the construction of Hadamard matrices, §§1–2, 5.3','https://arxiv.org/html/2610.27175v1'),
'BRUZDA-2026':('Bruzda, Czifra, Nagy and Szöllősi (2026), Power projections, Gram structures, and finite-field lifting','https://arxiv.org/html/2611.24322v1'),
'KOLP-8':('Kolpakov (2026), Butson Hadamard matrices of order 8q from finite fields, v1','https://hexagonmath.org/2612.01002v1'),
'KOLP-12':('Kolpakov (2026), Hadamard sections of Paley matrices, v1, Theorem 1.1 and §2.2','https://hexagonmath.org/2612.01003v1'),
'SCHUMER-2026':('Schumer (18 Dec 2026), Butson Hadamard matrices BH(106,6) and BH(118,6), §1','https://hexagonmath.org/pdf/2612.04056v1'),
'ZAI-4':('Zaitsev and collaborators, Quaternary Hadamard matrices — linked explicit matrices','https://www.cs.uleth.ca/~zaitsevv/quaternary.html'),
'GEXI-BH':('gexi, Butson/GH research archive v0.1.3 — selected constructions and scoped literature coverage','https://doi.org/10.5281/zenodo.25599331'),
'CHM':('Bruzda, Tadej and Życzkowski, Catalog of Complex Hadamard Matrices','https://matrix-toolbox.github.io/chm/'),
'DAWSON-1985':('Dawson (1985), A construction for generalized Hadamard matrices GH(4q,EA(q))','https://doi.org/10.1016/0378-3758(85)90030-8'),
'NUNEZ':('Nuñez Ponasso, Combinatorics of Complex Maximal Determinant Matrices, revised thesis','https://arxiv.org/abs/2404.09040v2'),
'DE-LAUNEY-DAWSON':('de Launey and Dawson (1994), asymptotic existence of generalized Hadamard matrices','https://doi.org/10.1016/0097-3165(94)90043-4'),
}
rec={}
def row(kind,n,k):
 return rec.setdefault((kind,n,k),{'id':f'{kind}-{n}-{k}','kind':kind,'order':n,'parameter':k,'status':'not-reviewed','basis':'Not covered by this bounded check','source':'','source_url':'','historical':'','note':'No conclusion in the checked sources; absence of an entry is not nonexistence or a verified open problem.','research_record':''})
def add(kind,n,k,status,basis,src,note='',replace=False):
 r=row(kind,n,k)
 if r['status'] in ('exists','nonexistence') and status in ('exists','nonexistence') and r['status']!=status:
  raise ValueError(f'Conflicting evidence {kind}({n},{k}): {r} versus {status} {src}')
 if r['status'] in ('exists','nonexistence') and not replace:return r
 if r['status']=='open-recent' and status=='open-historical':return r
 r.update(status=status,basis=basis,source=src,source_url=S[src][1],note=note)
 return r
# Small BH grid: exact source statuses (not bulk redistribution of matrix files).
for n in range(2,151):
 for k in range(2,18):row('BH',n,k)
for n,vals in json.loads((P/'bh-baseline.json').read_text()):
 assert len(vals)==16
 for k,v in enumerate(vals,2):
  r=row('BH',n,k)
  if v=='': assert not weight(n,k),(n,k)
  elif v=='U':add('BH',n,k,'open-recent','Source explicitly marks U','AALTO-BH','Source marks unknown as of 23 Nov 2026; not a guarantee of current global openness.')
  elif v=='0':add('BH',n,k,'nonexistence','Source reports zero classes','AALTO-BH','Reported nonexistence; check linked classification for proof.')
  else: add('BH',n,k,'exists','Source table reports existence','AALTO-BH','Source reports E or a positive classification count; counts are not reproduced here.')
  r['historical']='Butson Home: '+('blank / weight obstruction' if not v else 'U' if v=='U' else 'zero' if v=='0' else 'positive')
gh=json.loads((P/'gh-baseline.json').read_text())
assert len(gh)==239
assert {(n,k) for n,k,_,_ in gh}=={(n,k) for n in range(2,101) for k in range(2,n+1) if n%k==0 and pp(k)}
for n,k,s,m in gh:
 r=add('GH',n,k,{'E':'exists','N':'nonexistence','?':'open-historical'}[s], '2015 Table 3.1'+(f', method {m}' if m else ''),'LAMP-GH',
       'Marked unresolved in 2015; requires modern literature check.' if s=='?' else 'Source reports this precise elementary abelian group parameter.')
 r['historical']='Lampio 2015: '+s
# Recent published/preprint updates and source-explicit open targets.
for n in [16,17]:
 add('BH',n,15,'nonexistence','2026 preprint reports nonexistence','BRUZDA-2026','See the proof for the appropriate fixed order.',replace=True)
for n in range(2,100,2):add('BH',n,6,'exists','2026 survey cited in preprint introduction','SCHUMER-2026','All even orders below 100 are reported known; not an independent matrix replay.')
for n in (106,118,122,146,202):
 add('BH',n,6,'exists','2026 preprint: construction or cited source','SCHUMER-2026','106 and 118 are Theorems 1.1 and 1.2; others cited in §1.')
add('BH',134,6,'open-recent','Source states smallest undecided order 2p','SCHUMER-2026','Explicitly open to the authors on 18 Dec 2026; later coverage not ruled out.')
add('BH',40,5,'open-recent','Source explicitly states problem remains open','KOLP-8','Nuñez Ponasso Research Problem 9; remaining 8p case in v1, 10 Dec 2026.')
add('GH',40,5,'open-recent','Prime-alphabet equivalence to BH(40,5)','KOLP-8','At prime group order 5 the two existence questions are equivalent; source-specific open.')
for n in range(2,151):
 if n==2 or n%4==0:add('BH',n,2,'exists','Real Hadamard existence survey','EGAN-2026','Orders below 2000 divisible by four are reported known.')
 elif n>2:add('BH',n,2,'nonexistence','Classical order restriction','EGAN-2026','A real Hadamard matrix of order greater than two requires divisibility by four.')
 for q in [3,5,7,11,13,17]:
  if n==q*q:add('BH',n,6,'exists','General prime-square sixth-root construction','EGAN-2026','§5.3 cites Craigen and Szőllősi.')
for line in (P/'quaternary-points.csv').read_text().splitlines():
 if not line:continue
 n=int(line)
 add('BH',n,4,'exists','Linked explicit fourth-root matrix','ZAI-4','See individual construction file on the source page.')
# Field families; primary external-source claims and separately archived research.
for q in range(3,151,2):
 if not pp(q):continue
 p=primes(q)[0]
 for h,condition,src,note in [(4,True,'DAWSON-1985','Classical index-four family.'),(8,q>=7,'KOLP-8','Reported generalized Hadamard construction in v1.'),(12,q>=47 and q!=49,'KOLP-12','Reported Paley-section construction, not an exclusion outside its range.')]:
  if h*q<=2000 and condition:
   add('GH',h*q,q,'exists','Literature family: exact hypotheses satisfied',src,note)
   add('BH',h*q,p,'exists','Additive-character image of GH',src,note)
# Explicit public gexi archive records, with provenance label preserved.
for a in csv.DictReader((P/'research-parameters.csv').open()):
 n,q,p=map(int,[a['order'],a['field_order'],a['characteristic']])
 for kind,k in [('GH',q),('BH',p)]:
  r=add(kind,n,k,'exists','Archived verified construction','GEXI-BH','Archived v0.1.3 construction; global first discovery is not asserted.')
  r['research_record']=a['result_ids']+' | '+a['coverage_status']
# Elementary general conditions and derivations. Record source chain in words.
for (kind,n,k),r in list(rec.items()):
 if kind=='BH':
  if not weight(n,k):add(kind,n,k,'nonexistence','Proved necessary weight condition','LAM-LEUNG','n is not a nonnegative sum of prime divisors of k.')
  elif k%n==0:add(kind,n,k,'exists','Fourier construction','EGAN-2026','The n-point Fourier matrix uses n-th roots, which are k-th roots when n divides k.')
# GH quotient and character; negative transfer only for prime group, never extension fields.
for (kind,n,k),r in list(rec.items()):
 if kind!='GH':continue
 p=primes(k)[0]
 if r['status']=='exists':
  j=p
  while j<=k:
   if j<k:add('GH',n,j,'exists','Quotient of '+r['id'],r['source'],'Surjective additive group map preserves balanced row differences.')
   j*=p
  add('BH',n,p,'exists','Character image of '+r['id'],r['source'],'A nontrivial additive character maps each balanced difference to a vanishing row inner product.')
 elif r['status']=='nonexistence' and k==p:
  add('BH',n,p,'nonexistence','Prime-alphabet equivalence to '+r['id'],r['source'],'Prime phase vanishing sums force equal multiplicities; equivalence with GH over the cyclic group of prime order.')
 elif r['status']=='open-historical' and k==p:
  add('BH',n,p,'open-historical','Historical prime-alphabet open case',r['source'],'2015 source marks the equivalent GH question open; not yet a modern coverage verdict.')
# Prime BH positives/negatives may be transferred to the equivalent GH.
for (kind,n,k),r in list(rec.items()):
 if kind=='BH' and prime(k) and n%k==0 and r['status'] in ('exists','nonexistence') and ('GH',n,k) in rec:
  add('GH',n,k,r['status'],'Prime-alphabet equivalence to '+r['id'],r['source'],'Exact equivalence for prime k.')
# Multiples of the phase and tensor products (within the small BH grid).
for n in range(2,151):
 for k in range(2,18):
  r=row('BH',n,k)
  for d in range(2,k):
   parent=rec.get(('BH',n,d))
   if k%d==0 and parent and parent['status']=='exists':
    add('BH',n,k,'exists','Phase inclusion from '+parent['id'],parent['source'],'Every d-th root is a k-th root for d dividing k.')
  for a in range(2,math.isqrt(n)+1):
   if n%a:continue
   x=rec.get(('BH',a,k));y=rec.get(('BH',n//a,k))
   if x and y and x['status']==y['status']=='exists':
    add('BH',n,k,'exists','Tensor product '+x['id']+' × '+y['id'],x['source'],'Kronecker product; second source is accessible at its record ID.')
# If a larger phase is impossible, any divisor phase is impossible.
for n in range(2,151):
 for k in range(17,1,-1):
  r=row('BH',n,k)
  if r['status']=='nonexistence':
   for d in range(2,k):
    if k%d==0:add('BH',n,d,'nonexistence','Phase restriction from '+r['id'],r['source'],'A smaller phase alphabet is contained in the larger alphabet.')
# Dated living research increment. Only result/status rows; immutable archive is unchanged.
S['GEXI-BH-DEC24']=('gexi, 24 Dec 2026 living research increment, BH-011–015','https://github.com/GeXi-hub/butson-hadamard-existence-survey/blob/main/RESEARCH_UPDATE_2026-12-24.md')
for q in range(31,101,2):
 if not pp(q):continue
 p=primes(q)[0];n=20*q
 for kind,k in [('GH',q),('BH',p)]:
  r=add(kind,n,k,'exists','Verified family / archived result record','GEXI-BH-DEC24','BH-011: odd prime power q>=31, uniform sufficient threshold. Finite field certificates privately replayed; not an optimal threshold or blanket novelty claim.')
  r['research_record']='BH-011: uniform index-20 threshold (live 24 Dec increment); source overlap retained'
r=add('BH',58,10,'exists','Exact finite difference-family construction','GEXI-BH-DEC24','BH-012: 1653 row pairs and 1653 column pairs checked exactly; bounded coverage search only.')
r['research_record']='BH-012: live 24 Dec increment'
for r0 in csv.DictReader((P/'DEC24_FINITE_SCREEN.csv').open()):
 n,p,s,k=map(int,(r0['n'],r0['p'],r0['s'],r0['phase']))
 status='nonexistence' if r0['status']=='nonexistence' else 'not-reviewed'
 note=(f'Complete q=5 multiplicity/determinant screening; p={p}, s={s}; passes necessary tests only, not a witness of existence or a certified global open problem.' if status=='not-reviewed' else f'Complete q=5 screen: p={p}, s={s}, exclusion reason {r0["reason"]}; classical ordinary determinant overlap: {r0["classical_ordinary_determinant_overlap"]}.')
 r=add('BH',n,k,status,'BH-015 finite screen: '+r0['reason'],'GEXI-BH-DEC24',note)
 r['research_record']='BH-015: live 24 Dec increment; not an independent novelty count'
# Dec 25 dated evidence, no change to frozen archive.
S['GEXI-BH-DEC25']=('gexi, 25 Dec 2026 living increment BH-016–028','https://github.com/GeXi-hub/butson-hadamard-existence-survey/blob/main/RESEARCH_UPDATE_2026-12-25.md')
def research_point(kind,n,k,status,id,note):
 r=row(kind,n,k)
 old=r['status']
 if old in ('exists','nonexistence') and old!=status:raise ValueError((r,id))
 if old not in ('exists','nonexistence'):
  r=add(kind,n,k,status,'Dated research result '+id,'GEXI-BH-DEC25',note)
 # Retain older source and append the additional theorem locator where applicable.
 if not r['research_record']:r['research_record']=id
 elif id not in r['research_record']:r['research_record']+='; '+id
 return old
for h,fields,threshold,id in [(28,[383, 431, 443, 463, 467, 487, 491, 499, 523, 547, 563, 571, 587, 599, 607, 619],631,'BH-016'),(36,[9871, 9907, 9923],9967,'BH-017')]:
 for q in fields+[threshold]:
  for kind in ('GH','BH'):
   research_point(kind,h*q,q,'exists',id,'Explicit finite certificate; '+('prime additive-character image' if kind=='BH' else 'balanced field differences')+'; scope-limited priority candidate.')
def exclusion(n,k):
 f=primes(k)
 if len(f)!=2:return ''
 q,p=f
 if q<5 or n<=p or (n-p)%q:return ''
 s=(n-p)//q
 if s<1:return ''
 b=0;t=k
 while t%q==0:b+=1;t//=q
 if n==27 and p==7 and q==5:return 'BH-023'
 if n==36 and p==11 and q==5:return 'BH-024'
 if s<=3:return 'BH-020'
 if s in (4,5) and b==1:return 'BH-021'
 if q==7 and s in (7,8) and k==p*q:return 'BH-022'
 if q>=3*s*s+5*s+6 or p>=2*s**3+10*s*s+8*s+1 or (q>=4*s+10 and p>=2*(3*s*s+3*s+1)):return 'BH-019'
 return ''
# Update any currently indexed parameter resolved by these rules.
for kind,n,k in list(rec):
 if kind=='BH':
  id=exclusion(n,k)
  if id:research_point(kind,n,k,'nonexistence',id,'Nonexistence follows from the specified dated research theorem; prior published overlap is retained.')
# Selected small order pairs in the requested general families, with no arbitrary expansion of high powers.
for p in range(7,101):
 if not prime(p):continue
 for q in range(5,p):
  if not prime(q):continue
  for s in range(1,(100-p)//q+1):
   n=p+s*q;k=p*q;id=exclusion(n,k)
   if id:research_point('BH',n,k,'nonexistence',id,'Square-free phase instance of a dated general or small-order nonexistence theorem.')
# Distinct high-exponent examples, recorded as exact instances, not independent theorem counts.
for n,k,id in [(27,35,'BH-023'),(36,55,'BH-024'),(32,35,'BH-021'),(68,143,'BH-021')]:
 research_point('BH',n,k,'nonexistence',id,'Exact instance; see the broader theorem and phase scope.')

# Dec 26 exact new research points and separately credited older deduction.
S['GEXI-BH-DEC26']=('Xi Ge, 26 Dec 2026 living research increment BH-047–051','https://github.com/GeXi-hub/butson-hadamard-existence-survey/blob/main/RESEARCH_UPDATE_2026-12-26.md')
r=add('BH',30,26,'exists','Exact 30 by 30 bordered construction','GEXI-BH-DEC26','BH-047: all 435 row and 435 column pairs checked in Z[x]/Phi_26(x); p=13 case of Conjecture 1 in arXiv:2511.11230. Bounded novelty screening only.')
r['research_record']='BH-047'
for a in csv.DictReader((P/'DEC26_BH_POINTS.csv').open()):
 n,k,p,q,s=map(int,[a['n'],a['phase'],a['p'],a['q'],a['s']])
 assert n==p+s*q and k==p*q
 r=add('BH',n,k,'nonexistence','Dated exact proof, test '+a['method'],'GEXI-BH-DEC26',f'BH-051: proof applies to BH({n},{p}^a · {q}) for every a>=1. Candidate priority, not global-first assertion.')
 r['research_record']='BH-051'
S['SCHMIDT-WONG-XIANG']=('Schmidt–Wong–Xiang (2021), Butson construction for elementary abelian groups; tensor with H2','https://www3.ntu.edu.sg/home/Bernhard/Publications/pub/BH_Constructions.pdf')
add('BH',98,10,'exists','Literature deduction: BH(49,10) tensor real H2','SCHMIDT-WONG-XIANG','7=2+5 gives BH(49,10) by published construction; tensor with H2; not an independent new existence claim.')

# Dec 28 R9 recovery, ordinary BH only; four GH witnesses are indexed separately.
S['GEXI-BH-R9']=('R9 recovery and attribution audit, 28 December 2026','https://github.com/GeXi-hub/butson-hadamard-existence-survey/blob/main/BH_R9_RECOVERED_PROOF.md')
for a in csv.DictReader((P/'BH_R9_RECOVERED_POINTS.csv').open()):
 n,k=int(a['order']),int(a['phase'])
 src='GEXI-BH-R9'
 if a['attribution']=='external-derived' and a['method'].startswith('Bruzda'):src='BRUZDA-2026'
 if a['method'].startswith('Schmidt'):src='SCHMIDT-WONG-XIANG'
 if a['method'].startswith('Bruzda') and 'Remark' in a['method']:src='BRUZDA-2026'
 note=a['attribution']+'; see R9 attribution audit and exact verifier. Not a global-first assertion.'
 r=add('BH',n,k,a['status'],a['method'],src,note)
 r['research_record']='R9 recovery — priority pending' if a['attribution']=='historical-verified-priority-pending' else 'R9 recovery — external credit'
 if a['method']=='GH64 four-field witness':
  r=add('GH',n,k,'exists',a['method'],'GEXI-BH-R9','Same recovered construction as corresponding prime-phase BH; priority pending.')
  r['research_record']='R9 recovery — priority pending'

# 1 January 2027: verified ordinary BH phase families, separate BSHM register.
S['GEXI-BH-JAN01']=('Xi Ge and Zihong Tian, 1 January 2027 ordinary Butson phase-family increment','https://github.com/GeXi-hub/butson-hadamard-existence-survey/blob/main/BH_JAN01_PROOF.md')
for a in csv.DictReader((P/'JAN01_BH_POINTS.csv').open()):
 n,k,p,q,s=map(int,[a['n'],a['phase'],a['p'],a['q'],a['s']])
 assert n==p+s*q and k==p*q
 assert ('BH',n,k) not in rec, ('Existing entry',n,k)
 r=add('BH',n,k,'nonexistence','Dated exact ordinary BH theorem: '+a['method'],'GEXI-BH-JAN01',a['notes']+'. Bounded priority screening, not a global-first assertion.')
 r['research_record']=a['result_id']
out=sorted(rec.values(),key=lambda r:(r['kind'],r['order'],r['parameter']))
assert all(r['source'] in S for r in out if r['status']!='not-reviewed')
assert all(r['order']%r['parameter']==0 for r in out if r['kind']=='GH' and r['status']=='exists')
assert [row('BH',n,k)['status'] for n,k in [(15,12),(17,12),(19,15),(40,5),(134,6)]]==['open-recent']*5
assert row('GH',56,7)['status']=='exists'
assert row('BH',106,6)['status']=='exists'
assert row('BH',58,10)['status']=='exists'
assert row('BH',37,35)['status']=='not-reviewed'
assert row('BH',16,15)['status']=='nonexistence'
assert row('BH',12,4)['status']=='exists'
with (P/'catalog.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=out[0].keys());w.writeheader();w.writerows(out)
(P/'catalog.json').write_text(json.dumps({'last_checked':'2027-01-01','sources':{k:{'name':v[0],'url':v[1]} for k,v in S.items()},'records':out},ensure_ascii=False,separators=(',',':')))
from collections import Counter
print('Total rows',len(out),Counter(r['status'] for r in out));print('BH grid',Counter(r['status'] for r in out if r['kind']=='BH' and r['order']<=150 and r['parameter']<=17));print('GH historical grid',Counter(r['status'] for r in out if r['kind']=='GH' and r['order']<=100))
print('Recent BH source open:',[(r['order'],r['parameter']) for r in out if r['kind']=='BH' and r['status']=='open-recent'])
