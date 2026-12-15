"""Compare all cubic coefficients with an independent six-term expansion."""
import sys,subprocess
from pathlib import Path
from six_candidates import BASE,rows,seeds

if not __debug__:raise SystemExit("Run without -O")

def inputs(six):
    if six:
        for p,r in seeds():yield 6,6,p
    else:
        for n in (7,8):
            for p,c,info in rows(n,8):
                for q in range(max(p)+1,9):yield n,q,p

def run(six,cc):
    name="six_spokes" if six else "tight_spokes"
    base=BASE/("independent_"+name)
    src=(BASE/(name+".c")).read_text()
    start=src.index("static int add(const int *z){")
    end=src.index("\n}",start)+2
    src=src[:start]+"static int add(const int *z);"+src[end:]
    assert src.count("int main(")==1 and src.count("if(add(x))")==2
    src=src.replace("int main(","int original_main(")
    data=(src+"\n"+(BASE/"audit_minors.c").read_text()).encode()
    all_inputs=list(inputs(six))
    raw="".join(" ".join(map(str,(n,q,*p)))+"\n" for n,q,p in all_inputs).encode()
    for path,contents in [(base.with_suffix(".c"),data),(base.with_suffix(".in"),raw)]:
        if path.exists():assert path.read_bytes()==contents
        else:path.write_bytes(contents)
    exe=base.with_suffix(".exe")
    subprocess.run(cc+(["-DOLD_ONLY"] if six else [])+[str(base.with_suffix(".c")),"-o",str(exe)],check=True)
    result=subprocess.run([str(exe),str(base.with_suffix(".in"))],check=True,capture_output=True)
    words=result.stdout.decode().split()
    assert words[::2]==["tables","assignments","exact-rows"]
    count,trials,eq=map(int,words[1::2])
    assert count==len(all_inputs)
    assert trials==sum(62 if six else q*q for n,q,p in all_inputs)
    assert eq>0
    print(name,*words,flush=True)

if __name__=="__main__":
    for mode in (False,True):run(mode,sys.argv[1:] or ["clang","-O3"])
