"""Check all finite endpoint components directly with final budget 9."""
import fans7
from fans7 import universe,Counter,cliques,all_distances

def direct(n,f,L,D):
    U=universe(D,L,f,9,False)
    if len(U)+n>=20:
        Q=all_distances(D,U,f)
        assert next(cliques(Q,n,20,f,9),None) is None
    return Counter({len(U):1})
def main():
    fans7.extend=direct
    fans7.main()
if __name__=="__main__":main()
