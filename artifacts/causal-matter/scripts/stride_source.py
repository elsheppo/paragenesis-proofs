"""Specialize the original FP64 proposal at the degree and damping in stable.rs."""
from pathlib import Path

def specialize(src):
    active=src['active.cu']
    for old,new in ((b'std::sqrt(3.2 * k)',b'std::sqrt(2.05 * k)'),
                    (b'1. + 2. / (double(s) * s)',b'1. + 0.35 / (double(s) * s)')):
        assert active.count(old)==1
        active=active.replace(old,new)
    src['active.cu']=b'#define STRIDE_SPECIALIZED 1\n'+active
    for name in ('tight.cuh','kinetic.cuh'):
        src[name]=(Path('scripts')/name).read_bytes()

if __name__=='__main__':
    folder=Path("out/stride-source")
    folder.mkdir(parents=True,exist_ok=True)
    files={s:(Path('scripts')/s).read_bytes() for s in ('skip_gpu.cu','active.cu','stride.cu')}
    specialize(files)
    for name,data in files.items():
        (folder/name).write_bytes(data)
