"""Project a finite cloud onto the calibrated CCD, then fit a single Gaussian."""
import numpy as np
from scipy.optimize import least_squares
from scipy.special import ndtr

PIXEL = .228
FWHM = np.sqrt(8*np.log(2))


def project(x, cloud, blur_um, shift, *, as_sigma=False, radius=12):
    """Keep the counts and moments additive until the entire cloud is imaged."""
    x = np.asarray(x)
    cloud = np.asarray(cloud)
    if cloud.ndim != 2 or cloud.shape[1] != len(x) or len(cloud) < 2 or np.min(cloud) < 0:
        raise ValueError("need initial and final nonnegative profiles")
    pixels = np.arange(-radius, radius+1)+shift
    edges = np.arange(-radius, radius+2)+shift-.5
    sigma = blur_um/.532*PIXEL/(1. if as_sigma else FWHM)
    response = np.diff(ndtr((edges[:, None]-PIXEL*x[None, :])/sigma), axis=0)
    return dict(counts=(cloud@response.T).tolist(), mass=cloud.sum(1).tolist(),
                first=(cloud@x).tolist(), pixels=pixels.tolist())


def fit(frame):
    """Fit pixel centres with equal weights and a free constant background."""
    pixels = np.asarray(frame["pixels"])
    radius = len(pixels)//2
    moments = np.asarray(frame["first"])/np.asarray(frame["mass"])
    fits = []
    for y in np.asarray(frame["counts"]):
        y = y/y.sum()
        start = [max(y), y@pixels, np.sqrt(y@((pixels-y@pixels)**2)), 0.]
        def residual(p):
            height, center, width, base = p
            return base+height*np.exp(-.5*((pixels-center)/width)**2)-y
        fit = least_squares(residual, start, bounds=([0., -radius, .1, -1.],
                                                    [2., radius, 10., 1.]),
                            ftol=1.e-12, xtol=1.e-12, gtol=1.e-12)
        if not fit.success:
            raise ArithmeticError("camera fit")
        fits.append([float(fit.x[1]), float(FWHM*fit.x[2]), float(np.linalg.norm(fit.fun))])
    count = len(fits)-1
    return dict(moment=float((moments[-1]-moments[0])/count),
                camera=(fits[-1][0]-fits[0][0])/(count*PIXEL),
                width_px=fits[0][1], end_width_px=fits[-1][1],
                fitted_centres_px=[v[0] for v in fits],
                fit_residual_norm=max(v[2] for v in fits))


def observe(x, cloud, blur_um, shift, *, as_sigma=False, radius=12):
    return fit(project(x, cloud, blur_um, shift, as_sigma=as_sigma, radius=radius))
