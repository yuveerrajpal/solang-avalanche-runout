from pathlib import Path
import numpy as np

g = 9.81
ROOT = Path(__file__).resolve().parent.parent
DATA_FILE = ROOT / "data" / "profile_dhundi_srtm30m.csv"


def load_profile(path=DATA_FILE):
    data = np.genfromtxt(path, delimiter=",", comments="#", skip_header=2)
    return data[:, 0], data[:, 3]


def smooth(z, window=3):
    padded = np.pad(z, window // 2, mode="edge")
    return np.convolve(padded, np.ones(window) / window, mode="valid")


def slope_angles(x, z):
    return np.degrees(np.arctan2(z[:-1] - z[1:], np.diff(x)))


def find_release(x, z, min_angle=28):
    angles = slope_angles(x, z)
    return np.where(angles >= min_angle)[0][0]


def alpha_beta(x, z, start, sd=2.3):
    angles = slope_angles(x, z)

    i = start
    while angles[i] >= 28:
        i += 1
    while angles[i] >= 10:
        i += 1
    beta_point = i

    drop = z[start] - z[beta_point]
    dist = x[beta_point] - x[start]
    beta = np.degrees(np.arctan(drop / dist))
    alpha = 0.96 * beta - 1.4

    def where_line_hits(angle):
        line = z[start] - np.tan(np.radians(angle)) * (x - x[start])
        for j in range(beta_point, len(x)):
            if z[j] >= line[j]:
                gap_before = line[j - 1] - z[j - 1]
                gap_after = z[j] - line[j]
                frac = gap_before / (gap_before + gap_after)
                return x[j - 1] + frac * (x[j] - x[j - 1])
        return np.nan

    return {
        "beta": beta,
        "alpha": alpha,
        "beta_x": x[beta_point],
        "runout": where_line_hits(alpha),
        "runout_long": where_line_hits(alpha - sd),  # smaller angle = longer runout
        "runout_short": where_line_hits(alpha + sd),
    }


def voellmy_block(x, z, start, mu, xi, h=1.0):
    # dv/dt = g sin(theta) - mu g cos(theta) - g v^2 / (xi h)
    # du/ds = A - B u
    # u(s) = A/B + (u0 - A/B) * exp(-B s)

    B = 2 * g / (xi * h)
    u = 0.0
    moving = False
    xs = [x[start]]
    speeds = [0.0]

    for i in range(start, len(x) - 1):
        dx = x[i + 1] - x[i]
        dz = z[i + 1] - z[i]
        length = np.sqrt(dx**2 + dz**2)
        theta = np.arctan2(-dz, dx)
        A = 2 * g * (np.sin(theta) - mu * np.cos(theta))

        if not moving:
            if A <= 0:  # not steep enough to start sliding yet
                xs.append(x[i + 1])
                speeds.append(0.0)
                continue
            moving = True

        u_end = A / B + (u - A / B) * np.exp(-B * length)

        if u_end > 0:
            u = u_end
            xs.append(x[i + 1])
            speeds.append(np.sqrt(u))
        else:
            s_stop = np.log((u - A / B) / (-A / B)) / B  # where u hits 0
            x_stop = x[i] + dx * s_stop / length
            xs.append(x_stop)
            speeds.append(0.0)
            return x_stop, np.array(xs), np.array(speeds)

    return np.nan, np.array(xs), np.array(speeds)