"""Reproduce the first long channel, then omit two derivatives locally."""
from fractions import Fraction as Q
from pathlib import Path
import runpy


def main():
    source = Path(__file__).resolve().parents[1] / 'tower-and-anomaly' / 'check_ope.py'
    ope = runpy.run_path(str(source))
    f = ope['contacts'](28)['f7']
    rules = ope['recover'](f)
    block = ope['block']
    regular = f[2,2,0] - rules['a1[D,D]'] * block(1,2)[0] ** 2
    weight = ope['free_weight'](2,2)
    x, dx = block(2,2)
    y, dy = block(2,2)
    gamma = f[2,2,1] / (weight*x*y)

    def correction(dx, dy):
        return (regular - gamma*weight*(dx*y+x*dy)) / (x*y)

    reference = (rules['gamma[2,2]'],rules['a1[2,2]'])
    original = (gamma,correction(dx,dy))
    altered = (gamma,correction(0,0))
    if original != reference or original != (Q(-6,5),Q(-121,100)):
        raise ArithmeticError(f'Unexpected original channel: {original}')
    if altered != (Q(-6,5),Q(-1,100)):
        raise ArithmeticError(f'Unexpected derivative control: {altered}')
    print('                 gamma    change')
    for label, pair in [('Original',original),('No derivatives',altered)]:
        print(f'{label:16} {str(pair[0]):8} {pair[1]}')


if __name__ == '__main__':
    main()
