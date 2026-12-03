"""Adversarial minimization of the finite polynomial sufficient condition."""
from short_moments import catalog, measures, np
from verify_short_polynomial import WEIGHTS
from scipy.optimize import minimize

P = np.array(WEIGHTS)/100


def test(angles):
    c, g, h, data = measures(angles)
    d = g+h
    return (16150*h-(data*P).sum())/max(d, 1e-20), d, c


def objective(x, shape):
    score, d, _ = test(x.reshape(shape))
    return score/1000 if d > 1e-9 else 10.


def main():
    values = [test(a)[0] for _, a in catalog() if np.abs(np.cos(a)).max() > 1e-7]
    print("Patterns in coefficient-selection check:", len(values), "smallest ratio", min(values))
    print("The ratio is in millionths of hopping. A negative value would challenge the sufficient test.")
    rng = np.random.default_rng(202612035)
    for shape in [(1, 3), (1, 5), (2, 3), (3, 3), (4, 3), (4, 4), (5, 5)]:
        print("Free plaquette angles", shape, flush=True)
        for j in range(6):
            a = [rng.uniform(-np.pi, np.pi, shape), rng.normal(0, .36, shape),
                 np.pi/2+rng.normal(0, .31, shape), rng.choice([-1., 1.], shape)*np.pi/2+
                 rng.normal(0, .33, shape), rng.uniform(-1.2, 1.2, shape),
                 rng.normal(.5, .1, shape)][j]
            result = minimize(objective, a.ravel(), args=(shape,), method="L-BFGS-B",
                              options={"maxiter": 45, "ftol": 1e-11, "eps": 2e-7})
            if not result.success:
                print(j, "initial optimizer stopped:", result.message, "retrying by Powell", flush=True)
                retry = minimize(objective, result.x, args=(shape,), method="Powell",
                                 options={"maxiter": 100, "ftol": 1e-9, "xtol": 1e-7})
                if retry.fun <= result.fun or retry.success:
                    result = retry
            best = result.x.reshape(shape)
            score, d, c = test(best)
            print(j, "steps", result.nit, "ratio", round(score, 5), "d", round(d, 6),
                  "C", round(c, 6), "success", result.success, flush=True)
            if score < 0:
                print("candidate angles", best.tolist(), flush=True)


if __name__ == "__main__":
    main()
