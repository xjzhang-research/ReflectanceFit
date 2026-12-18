"""Run only raw/normalized/theoretical spectrum maps.
Use diagnostics.py to generate all three groups at once.
"""
from diagnostics import main, parser, run


def generate(source, config, sheet=None, min_fraction=.01, snr=10.):
    args=parser().parse_args(['--input',str(source),'--config',str(config)])
    args.sheet=sheet;args.min_baseline_fraction=min_fraction
    args.dark_noise_multiplier=snr;args.groups=['spectra']
    return run(args)


if __name__=='__main__':
    main(['spectra'])
