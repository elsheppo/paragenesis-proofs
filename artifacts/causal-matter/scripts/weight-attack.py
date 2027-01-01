"""Post-lock sensitivity to the error metric. No blind or timing credit."""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from stride_source import specialize

if not __debug__:
    raise RuntimeError("assertions required")
files={s:(Path("scripts")/s).read_bytes() for s in ["active.cu","skip_gpu.cu","stride.cu"]}
specialize(files)
def patch(name, old, new):
    assert files[name].count(old.encode())==1
    files[name]=files[name].replace(old.encode(),new.encode())

# The weight stays fixed from the first estimate until success or rollback.
# Add a local floor inside the existing loop. Same fields, timing unscored.
patch("tight.cuh","struct Tube {","static double surface_floor = 2.;\nstruct Tube {")
patch("tight.cuh","const double w = prev != 0.0 ? prev : lo(2000.0, hi(weight_floor,", """
        const int side=q.n;
        const int x0=i%side, x1=(i/side)%side, x2=i/(side*side);
        const bool skin= x0==0 || x0==side-1 || x1==0 || x1==side-1 || x2==0 || x2==side-1;
        const double floorW=skin ? hi(surface_floor,weight_floor) : weight_floor;
        const double w = prev != 0.0 ? prev : lo(2000.0, hi(floorW,""")
patch("stride.cu","    Report first[2];","""
    auto direct = solve(u,Direct);
    for (double w : {2.,12.,40.,90.}) {
        surface_floor = w;
        auto trial = solve(u,Guarded);
        double worst=0.,drift=0.,balance[3]={};
        if (trial.rows.size()!=u.p.size()) throw std::runtime_error("missing observation");
        for (size_t i=0; i<trial.rows.size(); ++i) {
            auto x=trial.rows[i];
            for (int j=0; j<76; ++j) {
                if(!std::isfinite(x[j])) throw std::runtime_error("nonfinite");
                worst=std::max(worst,std::abs(direct.rows[i][j]-x[j]));
                if (j<72) balance[j%3]+=.05*x[j];
            }
            for(int j=0;j<3;++j) drift=std::max(drift,std::abs(balance[j]-x[j+72]-(j==2?0.:.25*x[75])));
        }
        if (!(worst<=trial.bound+1e-9 && trial.bound<=.01 && drift<1e-9))
            throw std::runtime_error("validation");
        std::cout<<std::scientific<<std::setprecision(7)<<int(w)<<'\\t'<<trial.attempted<<'\\t'
            <<trial.accepted<<'\\t'<<trial.failed<<'\\t'<<trial.full*u.n*u.n*u.n<<'\\t'
            <<trial.charge(u.n)<<'\\t'<<trial.bound<<'\\t'<<worst<<'\\t'<<drift<<'\\n';
    }
    return 0;
    Report first[2];""")
with TemporaryDirectory() as t:
    d=Path(t)
    for name,src in files.items():
        (d/name).write_bytes(src)
    subprocess.run(["c++","-std=c++17","-O3","-DSKIP_HOST","-ffp-contract=off","-x","c++",
                    d/"stride.cu","-o",d/"run"],check=True)
    print("side\tcase\tfloor\tattempted\taccepted\tfailed\tfull\tcharge\tbound\tworst\tdrift")
    for case in [310,313,319]:
        inputs=subprocess.check_output(["target/release/examples/stride","--input",f"32:{case}"])
        result=subprocess.check_output([d/"run"],input=inputs).decode().splitlines()
        assert len(result)==4
        for line in result:
            print("32",case,line,sep="\t")
