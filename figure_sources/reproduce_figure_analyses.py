from pathlib import Path
import argparse,subprocess,sys
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parent
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,help='Fresh absent/empty run directory.')
    args=p.parse_args()
    entry=ROOT.parent/'reproduce.py'
    if not entry.is_file():raise FileNotFoundError(entry)
    command=[sys.executable,str(entry),'--mode','figures']
    if args.output:command+=['--output',str(args.output.resolve())]
    subprocess.run(command,check=True,cwd=entry.parent)
if __name__=='__main__':main()
