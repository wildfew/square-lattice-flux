"""Independent diagnostic using site matrices on tori larger than the longest walk."""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['MKL_NUM_THREADS'] = '1'
from check_coarse_trace import finite_matrices, fields, eight_steps, np


def main():
    side = 26
    rng = np.random.default_rng(260605)
    shape = (side, side)
    vol = side**2
    parity = (-1.)**np.indices(shape).sum(axis=0)
    samples = [('flat', np.zeros(shape))] + list(fields(side, rng))
    for n in range(12):
        noise = rng.normal(size=shape)
        amplitude = [0.001, 0.02, 0.1, 0.3][n % 4]
        u = (noise-noise.mean())*amplitude
        samples += [('near-flat', u), ('near-checker', np.pi/2+parity*.79+u)]
    sites = np.indices(shape).reshape(2, -1)
    i, j = np.sort(abs((sites[:, :, None]-sites[:, None, :]+side//2) % side-side//2), axis=0)
    masks = [(i == 0) & (j == 0), (i == 0) & (j == 2),
             (i == 1) & ((j == 1) | (j == 3)), (i == 2) & (j == 2)]
    worst = 0.
    for name, phi in samples:
        H, T = finite_matrices(phi, rng)
        K = H@H-4*np.eye(vol)
        R = K@K-12*np.eye(vol)-T
        m = np.vdot(R, R).real/vol
        moment = np.vdot(R, K@R).real/vol
        masses = np.array([sum((abs(R[mask])**2))/vol for mask in masks])
        worst = max(worst, abs(masses.sum()-m), abs(m-eight_steps(phi)))
        c = np.cos(phi)
        g = (c*c).mean()
        h = z = d2 = 0.
        for axis in (0, 1):
            other = np.roll(phi, 1, axis)
            pair = 1+np.cos(phi+other)
            h += pair.mean()/2
            z += (pair*(2-c-np.cos(other))).mean()/4
            d2 += (2-2*np.cos(phi-np.roll(phi, 2, axis))).mean()
        slack = 4032*h-moment-120*z-10*d2
        assert slack >= -1e-7 and m <= 416*h+16*g+1e-7
        if name == 'flat':
            assert abs(moment-8064) < 1e-7 and abs(slack) < 1e-7
        # Independent evaluation of the coarse polynomial, including the quartic row.
        vals = [m]
        a = R
        for _ in range(4):
            a = (T@a)/4
            vals.append(np.vdot(R, a).real/vol)
        weights = [[48.75, -34, 18, -6, 10.5], [-35.5, -29.4, 51.7],
                   [-77, -26.3, 55.6], [-104.8, -2.4, 73]]
        caps = [masses@[55, 65, 70, 77], -m, -43*m, -76*m]
        for w, bound in zip(weights, caps):
            assert np.dot(w, vals[:len(w)]) <= bound+1e-7
        assert 16150*h-caps[0] >= -8610*(g+h)-1e-7
        if name not in ['near-flat', 'near-checker']:
            print(name, 'h, M, J, slack:', *(round(float(t), 7) for t in (h, m, moment, slack)))
    assert worst < 1e-7
    print('Checked', len(samples), 'site matrices of side', side,
          'with independent twists. Maximum residual discrepancy below 1e-7.')


if __name__ == '__main__':
    main()
