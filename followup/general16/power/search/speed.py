"""Based on Alexey Kravatskiy's refine_9.minimax (MIT). Store factors column-major."""

import numpy as np
from scipy.linalg.lapack import dpotrf, dpotrs
from scipy.linalg.blas import dsyrk


def minimax(matrix, residual, u, tol=1e-8):
    """Predictor-corrector steps for min 0.5 ||p||² + t subject to A p + r <= u t."""
    weights = np.maximum(1, np.linalg.norm(matrix, axis=1))
    a = matrix / weights[:, None]
    r = residual / weights
    u = u / weights
    gram = np.asfortranarray(a @ a.T)
    size = len(r)
    eye = np.diag_indices(size)
    y = np.ones(size)
    y /= u @ y
    t = 0
    z = np.maximum(gram @ y - r, 0) + 0.1
    for _ in range(45):
        err = r - gram @ y - u * t
        dual = 1 - u @ y
        gap = z @ y
        if gap < tol and np.max(np.abs(err + z)) < tol:
            break
        diag = z / y
        hessian = gram.copy(order="F")
        hessian[eye] += diag + 1e-14
        factor, info = dpotrf(hessian, lower=True, overwrite_a=True, clean=False)
        if info:
            hessian = gram.copy(order="F")
            hessian[eye] += diag + 1e-10
            factor, info = dpotrf(hessian, lower=True, overwrite_a=True, clean=False)
            if info:
                raise ArithmeticError("singular Newton system")
        q, w0 = dpotrs(factor, np.stack([u, err]).T, lower=True, overwrite_b=True)[0].T
        correction = 0
        for stage in range(2):
            w = (
                w0
                if stage == 0
                else dpotrs(factor, err + correction, lower=True, overwrite_b=True)[0]
            )
            dt = (u @ w - dual) / (q @ u)
            dy = w - q * dt
            dz = correction - z - diag * dy
            sy = 1 / max(1, np.max(-dy / y))
            sz = 1 / max(1, np.max(-dz / z))
            if stage == 0:
                mu = min(1.0, (y + sy * dy) @ (z + sz * dz) / gap) ** 3 * gap / size
                correction = (mu - dy * dz) / y
        y += 0.993 * sy * dy
        z += 0.993 * sz * dz
        t += 0.993 * sz * dt
    return -a.T @ y, t, y / weights
