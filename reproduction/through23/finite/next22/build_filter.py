"""Re-use the exact six-point obstruction in dimensions 7 and 8, up to 9 colors."""
from pathlib import Path
import subprocess,sys,hashlib,time
if not __debug__:raise SystemExit("Run without -O")
base=Path(__file__).resolve().parent
src=(base.parent/"upstream7"/"filter61.c").read_text()
def replace(old,new):
    global src
    assert src.count(old)==1,old
    src=src.replace(old,new)

replace("for six-point patterns","for seven- and eight-point patterns")
replace("#define DIM 56","#define DIM 165\n#define ROWS 630\nstatic int size;")
replace("typedef i64 Mat[DIM][DIM];","typedef i64 Mat[ROWS][DIM];")
replace("typedef residue FpMat[DIM][DIM];","typedef residue FpMat[ROWS][DIM];")
replace("56 * 2^56 * 2^52 < 2^114","165 * 2^56 * 2^52 < 2^116")
replace("static int g[6][6],q,num3,mon[6][6][6],num2,idx[21][2],nt,tr[10][3];",
        "static int g[8][8],q,num3,mon[9][9][9],num2,idx[45][2],nt,tr[35][3];")
replace("i<=5;i++)for(int j=i+1;j<=5;j++)for(int k=j+1;k<=5;k++)",
        "i<size;i++)for(int j=i+1;j<size;j++)for(int k=j+1;k<size;k++)")
replace("for(int i=0;i<6;i++)for(int j=i+1;j<6;j++){\n    int c=*s++-'0';if(c<0||c>5)abort();",
        "for(int i=0;i<size;i++)for(int j=i+1;j<size;j++){\n    int c=*s++-'0';if(c<0||c>8)abort();")
replace("for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)for(int k=j+1;k<6;k++)",
        "for(int i=0;i<size;i++)for(int j=i+1;j<size;j++)for(int k=j+1;k<size;k++)")
replace("if(argc<3||argc>4)return 2;",
        "if(argc!=4)return 2; size=atoi(args[3]); if(size!=7&&size!=8)return 2;")
replace("int limit=argc>3?atoi(args[3]):2000000;","int limit=20000000;")
replace("if(buf[15]!='\\n')abort();",
        "int j=size*(size-1)/2; if(buf[j]!=' '||buf[j+2]!='\\n')abort();")
replace("n%50000==0","n%5000==0")
replace("if(ferror(in)||fclose(in)||fclose(out))return 5;",
        "if(n==limit||ferror(in)||fclose(in)||fclose(out))return 5;")
source=base/"endfilter.c"
if source.exists():assert source.read_text()==src
else:source.write_bytes(src.encode())
if __name__=="__main__":
    exe=source.with_suffix(".exe")
    subprocess.run(sys.argv[2:]+[str(source),"-o",str(exe)],check=True)
    for k in map(int,sys.argv[1]):
        for n in (7,8):
            root=base/f"end{n}_{k}"
            dest=root.with_suffix(".filtered")
            inp=root.with_suffix(".orbits")
            idx=0
            t=time.monotonic()
            print("start",n,k,flush=True)
            tmp=root.with_suffix(".tmpfilter")
            subprocess.run([str(exe),str(inp),str(tmp),str(n)],check=True)
            raw=tmp.read_bytes()
            if dest.exists():assert dest.read_bytes()==raw
            else:dest.write_bytes(raw)
            print("done",n,k,raw.count(b"\n"),hashlib.sha256(raw).hexdigest(),round(time.monotonic()-t,1),flush=True)
