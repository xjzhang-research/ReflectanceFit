"""Run only fixed-wavelength raw traces and optics.py theoretical R(d).
Use diagnostics.py to generate all three groups at once.
"""
from diagnostics import main, parser, run


def generate(source, config, sheet=None):
    args=parser().parse_args(['--input',str(source),'--config',str(config)])
    args.sheet=sheet;args.groups=['fixed']
    return run(args)


if __name__=='__main__':
    main(['fixed'])
