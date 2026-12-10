"""Command line interfaces. Run python phase2.py --help."""
import argparse
from contextlib import contextmanager
import os
from pathlib import Path
from tempfile import TemporaryDirectory

from polscatter.data import ROOT, laser_lines, read_config


@contextmanager
# 所有命令共用的输出保护。先写到同一父目录下的临时位置，成功后再改名，已有结果目录会被拒绝。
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


# 解析 PowerShell 传来的参数，然后把输入路径和输出目录交给对应模块。
def main():
    cli = argparse.ArgumentParser(description="Phase II spectropolarimetric suspension study")
    sub = cli.add_subparsers(dest="action",required=True)
    # 每个子命令都有自己的输入参数，也都需要一个新输出目录。
    for name in ("simulate","shapes","shape-report","reduce","reduce-shapes","classify","transfer","predict","plot"):
        p=sub.add_parser(name)
        p.add_argument("--out",required=True,type=Path)
        if name in ("simulate","classify","transfer"):
            p.add_argument("--lasers",default=ROOT/"config/lasers.csv",type=Path)
        if name=="shapes":
            from polscatter.shape_study import add_arguments
            add_arguments(p)
        elif name=="shape-report":
            p.add_argument("pilot",type=Path)
            p.add_argument("--survey",type=Path)
            p.add_argument("--paired-direct",type=Path,help="Directly solved matched-fragment spectrum")
            p.add_argument("--measured-blanks",type=Path)
        elif name=="simulate":
            p.add_argument("--design",default=ROOT/"config/study.json",type=Path)
        elif name in ("reduce","reduce-shapes"):
            p.add_argument("manifest",type=Path)
            p.add_argument("--camera",default=ROOT/"config/camera.json",type=Path)
            if name=="reduce-shapes":
                p.add_argument("--design",type=Path,default=ROOT/"config/shapes.json")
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
    # 设置散射计算的 JIT 与缓存路径。后面才导入各模块，使这些设置能被读取。
    os.environ.setdefault("MIEPYTHON_USE_JIT","1")
    os.environ.setdefault("MPLCONFIGDIR",str(ROOT/".cache/mpl"))
    os.environ.setdefault("NUMBA_CACHE_DIR",str(ROOT/".cache/numba"))
    # 按子命令分派任务。入口只负责调度，各模块负责具体计算。
    with new_run(args.out) as out:
        if args.action=="shapes":
            from polscatter.shape_study import run
            run(args,out)
        elif args.action=="shape-report":
            from polscatter.shape_report import report
            report(args.pilot,args.survey,out,args.measured_blanks,args.paired_direct)
        elif args.action=="simulate":
            from polscatter.physics import simulate
            simulate(read_config(args.design),out,laser_lines(args.lasers))
        elif args.action=="reduce-shapes":
            from polscatter.shape_measurements import reduce_shape_measurements
            reduce_shape_measurements(args.manifest,read_config(args.camera),read_config(args.design),out)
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
