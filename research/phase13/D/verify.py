import json,random,time
from pathlib import Path
from spectral import *

def rank(a):
    a=[list(map(Fraction,r)) for r in a];r=0
    if not a:return 0
    for j in range(len(a[0])):
        k=next((k for k in range(r,len(a)) if a[k][j]),None)
        if k is None:continue
        a[k],a[r]=a[r],a[k]
        for i in range(r+1,len(a)):
            if a[i][j]:
                c=a[i][j]/a[r][j];a[i]=[x-c*y for x,y in zip(a[i],a[r])]
        r+=1
        if r==len(a):break
    return r

def main():
    t=time.perf_counter();rec=certificate(); rng=random.Random(1304);counters={'unwrapped_rank':0,'folded_difference':0,'sparse_rank':0,'projector_identity':0,'full_width_sparse':0}
    for n in range(4,65,2):
        for s in range((n//2).bit_length()):
            q=1<<s
            assert exact_small_rank(n,q,2**16)==n-unwrapped_zero_count(n,q);counters['unwrapped_rank']+=1
            for modulus in (2,4,8,16):
                for d in range(1,n+1):
                    if n%d:continue
                    brute=[0]*d
                    for i in range(n):brute[i%d]+=field(i,n,q,modulus)-field(i-1,n,q,modulus)
                    assert difference_fold(n,q,modulus,d)==brute;counters['folded_difference']+=1
    for g in (1,2,4,8):
        for copies in (1,2,3):
            n=5*g*copies
            for _ in range(30):
                a=[rng.randrange(n) for _ in range(rng.randrange(21))]
                gram=[[projector_entry(x,y,n,g) for y in a] for x in a]
                assert rank(gram)==sparse_rank(a,g);counters['sparse_rank']+=1
            for _ in range(20):
                a,b=rng.randrange(n),rng.randrange(n)
                assert sum(projector_entry(a,k,n,g)*projector_entry(k,b,n,g) for k in range(n))==projector_entry(a,b,n,g);counters['projector_identity']+=1
    for _ in range(100):
        a=[rng.randrange(N) for _ in range(rng.randrange(17))]
        gram=[[projector_entry(x,y,N) for y in a] for x in a]
        assert rank(gram)==sparse_rank(a);counters['full_width_sparse']+=1
    assert sparse_rank(range(1024))==1024
    assert sparse_rank([0,256,512,768,1024])==4
    assert sparse_rank([0,1280,N-1280])==1
    rec['verification_counts']=counters;rec['total_verification_units']=sum(counters.values())+9+3
    rec['sparse_examples']={'addresses_0_through_1023_rank_gain':1024,'five_same_class_rank_gain':4,'three_congruent_addresses_rank_gain':1,'one_edit_rank_gain':1}
    rec['elapsed_seconds']=time.perf_counter()-t
    rec['scope']='exact symbolic rank certificates and small explicit polynomial/projector checks; no N-length allocation, GPU or hardware benchmark'
    Path(__file__).with_name('receipt.json').write_text(json.dumps(rec,indent=2)+'\n');print(counters,rec['total_verification_units'],rec['elapsed_seconds'])
if __name__=='__main__':main()
