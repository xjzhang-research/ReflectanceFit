"""Run only the time-thickness grid scan. No optimization.
Use diagnostics.py to generate all three groups at once.
"""
from diagnostics import main, parser, run


def generate(input_path, config_path, sheet=None, etch_start=0., duration=None, step=1.):
    args=parser().parse_args(['--input',str(input_path),'--config',str(config_path)])
    args.sheet=sheet;args.time_zero=etch_start;args.time_range=None if duration is None else (0,duration)
    args.thickness_step=step;args.groups=['loss']
    return run(args)


if __name__=='__main__':
    main(['loss'])
