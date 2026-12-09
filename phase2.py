"""Command line interfaces. Run python phase2.py --help."""
import argparse
from contextlib import contextmanager
import os
from pathlib import Path
from tempfile import TemporaryDirectory

from polscatter.data import ROOT, laser_lines, read_config


@contextmanager
def new_run(out):
    out = Path(out).resolve()
    if out.exists():
        raise FileExistsError(f"Choose a new output directory: {out}")
    out.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(prefix="phase2-",dir=out.parent) as temp:
        run = Path(temp)/"run"
        run.mkdir()
        yield run
        run.rename(out)
    print(out)


def main():
    cli = argparse.ArgumentParser(description="Phase II spectropolarimetric suspension study")
    sub = cli.add_subparsers(dest="action",required=True)
    for name in ("simulate","reduce","classify","transfer","predict","plot"):
        p=sub.add_parser(name)
        p.add_argument("--out",required=True,type=Path)
        if name in ("simulate","classify","transfer"):
            p.add_argument("--lasers",default=ROOT/"config/lasers.csv",type=Path)
        if name=="simulate":
            p.add_argument("--design",default=ROOT/"config/study.json",type=Path)
        elif name=="reduce":
            p.add_argument("manifest",type=Path)
            p.add_argument("--camera",default=ROOT/"config/camera.json",type=Path)
        elif name=="plot":
            p.add_argument("classification", type=Path, help="Directory with saved classification tables and run.json")
        elif name=="predict":
            p.add_argument("model",type=Path)
            p.add_argument("dataset",type=Path)
        else:
            p.add_argument("dataset",type=Path)
            if name=="transfer":
                p.add_argument("measured",type=Path)
                p.add_argument("--test-day",action="append",required=True)
            else:
                p.add_argument("--test-day",action="append")
                p.add_argument("--blank-variation",type=Path)
    args=cli.parse_args()
    os.environ.setdefault("MIEPYTHON_USE_JIT","1")
    os.environ.setdefault("MPLCONFIGDIR",str(ROOT/".cache/mpl"))
    os.environ.setdefault("NUMBA_CACHE_DIR",str(ROOT/".cache/numba"))
    with new_run(args.out) as out:
        if args.action=="simulate":
            from polscatter.physics import simulate
            simulate(read_config(args.design),out,laser_lines(args.lasers))
        elif args.action=="reduce":
            from polscatter.imaging import reduce_measurements
            reduce_measurements(args.manifest,read_config(args.camera),out)
        elif args.action=="plot":
            from polscatter.figures import plot_saved
            plot_saved(args.classification, out)
        elif args.action=="predict":
            from polscatter.deploy import predict
            predict(args.model,args.dataset,out)
        else:
            from polscatter.evaluate import classify, transfer
            if args.action=="transfer":
                transfer(args.dataset,args.measured,laser_lines(args.lasers),args.test_day,out)
            else:
                classify(args.dataset,laser_lines(args.lasers),args.test_day,args.blank_variation,out)


if __name__=="__main__":
    main()
