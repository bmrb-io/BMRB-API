""" Pure geometry on numpy arrays: hydrogen placement, ring planes, and donor-ring contact measures. """

import numpy as np


def unit(vector: np.ndarray) -> np.ndarray:
    return vector / np.linalg.norm(vector, axis=-1, keepdims=True)


def place_bisector(center: np.ndarray, a: np.ndarray, b: np.ndarray, bond: float) -> np.ndarray:
    """ A hydrogen on an sp2 atom with two heavy neighbors a and b: in their plane, on the bisector,
    pointing away from both. """

    return center + bond * unit(unit(center - a) + unit(center - b))


def place_dihedral(a: np.ndarray, b: np.ndarray, c: np.ndarray, bond: float, angle_deg: float,
                   dihedral_deg: float) -> np.ndarray:
    """ The position d with |c-d| = bond, angle b-c-d = angle, and dihedral a-b-c-d = dihedral (NeRF). """

    angle, dihedral = np.radians(angle_deg), np.radians(dihedral_deg)
    bc = unit(c - b)
    n = unit(np.cross(b - a, bc))
    m = np.cross(n, bc)
    local = np.array([-bond * np.cos(angle), bond * np.sin(angle) * np.cos(dihedral),
                      bond * np.sin(angle) * np.sin(dihedral)])
    return c + local[0] * bc + local[1] * m + local[2] * n


def ring_plane(coords: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """ The centroid, unit normal and planarity (RMS distance of the atoms from the best plane, Å) of a ring. """

    centroid = coords.mean(axis=0)
    _, singular, vt = np.linalg.svd(coords - centroid)
    normal = vt[2]
    return centroid, normal, float(singular[2] / np.sqrt(len(coords)))


def angle_between(u: np.ndarray, v: np.ndarray) -> np.ndarray:
    """ Angles between rows of u and v, in degrees. """

    cos = np.sum(unit(u) * unit(v), axis=-1)
    return np.degrees(np.arccos(np.clip(cos, -1.0, 1.0)))


def contact_measures(n: np.ndarray, h: np.ndarray, centroid: np.ndarray, normal: np.ndarray,
                     ring_atoms: np.ndarray) -> dict:
    """ Measures for donor-ring pairs; every argument has one row per pair.

    n, h, centroid, normal: (k, 3). ring_atoms: (k, 6, 3), padded with NaN for 5-membered rings.

    d_hm: H to ring centroid (M). d_nm: N to centroid.
    height: distance of H from the ring plane. offset: distance from the centroid to the foot of the
      perpendicular from H to the plane (0 = H directly over the center).
    theta: angle between the centroid->H vector and the ring normal (0-90; 0 = over the center).
    angle_nhm: the N-H...M angle at H (180 = N-H points straight at the centroid).
    angle_nh_normal: angle between the N->H direction and the normal pointing from H's side
      into the ring (0-180; 0 = N-H perpendicular to the ring, pointing into its face).
    d_h_ring_atom_min: H to the nearest ring atom.
    """

    to_h = h - centroid
    d_hm = np.linalg.norm(to_h, axis=-1)
    signed_height = np.sum(to_h * normal, axis=-1)
    height = np.abs(signed_height)
    offset = np.sqrt(np.maximum(d_hm ** 2 - height ** 2, 0.0))
    theta = np.degrees(np.arccos(np.clip(height / np.maximum(d_hm, 1e-9), 0.0, 1.0)))
    # The normal pointing from the ring towards the H's side
    facing = normal * np.where(signed_height >= 0, 1.0, -1.0)[:, None]
    angle_nhm = angle_between(n - h, centroid - h)
    angle_nh_normal = angle_between(h - n, -facing)
    d_atoms = np.linalg.norm(ring_atoms - h[:, None, :], axis=-1)
    d_h_ring_atom_min = np.nanmin(d_atoms, axis=1)
    return {
        'd_hm': d_hm, 'd_nm': np.linalg.norm(n - centroid, axis=-1), 'height': height, 'offset': offset,
        'theta': theta, 'angle_nhm': angle_nhm, 'angle_nh_normal': angle_nh_normal,
        'd_h_ring_atom_min': d_h_ring_atom_min,
    }


def dihedral(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> float:
    """ The dihedral angle p0-p1-p2-p3 in degrees. """

    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1, v), w), np.dot(v, w))))
