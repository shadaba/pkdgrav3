"""Write equal-mass dark-matter particles to a tipsy standard (big-endian) file."""
import numpy as np

def write_tipsy_dark(filename, pos, vel, mass, eps=0.0, time=1.0):
    n = len(pos)
    hdr = np.zeros(1, dtype=[('time', '>f8'), ('n', '>i4'), ('ndim', '>i4'), ('nsph', '>i4'),
                             ('ndark', '>i4'), ('nstar', '>i4'), ('pad', '>i4')])
    hdr['time'], hdr['n'], hdr['ndim'], hdr['ndark'] = time, n, 3, n
    d = np.zeros(n, dtype=[('mass', '>f4'), ('pos', '>f4', 3), ('vel', '>f4', 3), ('eps', '>f4'), ('phi', '>f4')])
    d['mass'], d['pos'], d['vel'], d['eps'] = mass, pos, vel, eps
    with open(filename, 'wb') as f:
        hdr.tofile(f)
        d.tofile(f)
