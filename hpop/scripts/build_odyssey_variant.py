"""Build the separate, continuously integrated Mars Odyssey historical solution using cached JPL data.
This never touches the primary mission, source trajectory or catalog. Rebuild outside the
checkout by default; pass --web only to explicitly export the optional UI card.
"""
import argparse,subprocess,sys
from pathlib import Path
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[2]);p.add_argument('--out',type=Path,required=True);p.add_argument('--web',type=Path,help='Optional webui/data/model_variants directory.');args=p.parse_args()
    scripts=Path(__file__).resolve().parent;cache=args.root/'hpop/data/flight_ephem/mars_odyssey'
    def call(name,*extra):subprocess.run([sys.executable,'-B',str(scripts/name),'--root',str(args.root),'--out',str(args.out),*map(str,extra)],check=True)
    if not all((cache/f).is_file() for f in ('moi_1min.txt','peri2_1min.txt')):
        raise SystemExit('Minute reference inputs missing. Run fetch_odyssey_moi.py --out '+str(cache)+' to retrieve the two official JPL caches.')
    call('odyssey_cruise_solution.py');call('odyssey_capture_solution.py','--cache',cache);call('package_odyssey_variant.py',*(['--web',args.web] if args.web else []));call('verify_odyssey_variant.py')

