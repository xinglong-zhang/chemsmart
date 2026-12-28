"""
Geometric calculations and molecular structure analysis utilities.

This module provides functions for geometric analysis of molecular structures,
including collinearity testing and moment of inertia calculations. These
utilities are essential for computational chemistry applications involving
molecular geometry optimization and thermochemical property calculations.

Key functionality includes:
- Collinearity detection for three-point systems
- Moment of inertia tensor calculations for molecular systems
- Principal axis determination for rotational analysis
- Molecular volume calculations using various methods
"""

import itertools
import logging
import math

import numpy as np

from chemsmart.utils.periodictable import PeriodicTable
from chemsmart.utils.utils import kabsch_align

logger = logging.getLogger(__name__)
_pt = PeriodicTable()


def get_coordinating_atoms(
    metal_index,
    elements,
    coordinates,
    tau_primary=1.15,
    tau_secondary=1.35,
    expand_cutoff=1.6,
):
    """Categorize atoms coordinating to a metal by covalent-radius ratio.

    Direct ligands are assigned via metal–atom covalent-radius ratios.
    For XYZ inputs without connectivity, a purely geometric expansion then
    pulls in covalently bound partner atoms of those direct ligands (for
    example the O of CO, or H of H2O) that lie within ``expand_cutoff`` of
    any primary-sphere atom. No topology / residue metadata is used.

    Parameters
    ----------
    metal_index : int
        0-based index of the metal center.
    elements : sequence of str
        Element symbols for all atoms.
    coordinates : array-like
        Cartesian coordinates, shape ``(n_atoms, 3)``.
    tau_primary, tau_secondary : float
        Radius-ratio thresholds for the primary and secondary shells.
    expand_cutoff : float
        Distance (Å) used to expand from direct ligands to their bound
        partners. Set to ``0`` or ``None`` to disable expansion.

    Returns
    -------
    tuple[list[int], list[int]]
        ``(primary_sphere, secondary_sphere)`` as 0-based atom indices.
        Expanded partner atoms are placed in ``secondary_sphere`` when they
        are not already primary.
    """
    primary_sphere = []
    secondary_sphere = []

    coordinates = np.asarray(coordinates, dtype=float)
    xyz_m = coordinates[metal_index]
    element_m = elements[metal_index]
    r_m = _pt.covalent_radius(element_m)

    distances = np.linalg.norm(coordinates - xyz_m, axis=1)

    for idx, (element, dist) in enumerate(zip(elements, distances)):
        if idx == metal_index:
            continue

        # Hydride / hydrogen exception: tight catalytic hydrides.
        if element == "H" and dist <= 1.8:
            primary_sphere.append(idx)
            continue

        r_a = _pt.covalent_radius(element)
        ratio = dist / (r_m + r_a)

        if ratio <= tau_primary:
            primary_sphere.append(idx)
        elif ratio <= tau_secondary:
            secondary_sphere.append(idx)

    # Captures the second atom of diatomic ligands and similar small molecules.
    if primary_sphere and expand_cutoff:
        primary_set = set(primary_sphere)
        secondary_set = set(secondary_sphere)
        primary_coords = coordinates[primary_sphere]
        for idx in range(len(elements)):
            if (
                idx == metal_index
                or idx in primary_set
                or idx in secondary_set
            ):
                continue
            partner_dists = np.linalg.norm(
                primary_coords - coordinates[idx], axis=1
            )
            if np.min(partner_dists) <= expand_cutoff:
                secondary_sphere.append(idx)
                secondary_set.add(idx)

    return primary_sphere, secondary_sphere


def is_collinear(coords, tol=1e-2):
    """
    Check if three points are collinear using cross product method.

    Determines whether three points lie on the same straight line by
    calculating the cross product of vectors formed by the points.
    Used for identifying linear molecular configurations.

    Args:
        coords (array-like): List or array of three coordinate points,
            each containing [x, y, z] coordinates.
        tol (float, optional): Tolerance for collinearity test.
            Defaults to 1e-2.

    Returns:
        bool: True if points are collinear within tolerance, False otherwise.
    """
    a = coords[0]
    b = coords[1]
    c = coords[2]
    vec1 = np.array(b) - np.array(a)
    vec2 = np.array(c) - np.array(a)
    cross_product = np.cross(vec1, vec2)
    return (
        np.linalg.norm(cross_product) < tol
    )  # If cross product is close to zero, points are collinear


# def calculate_moments_of_inertia(mass, coords):
#     """Calculate the principal moments of inertia from mass and coordinates.
# Mass parameter is a list of atomic masses
# corresponding to each coordinate in coords."""
#     # Convert inputs to numpy arrays
#     mass = np.array(mass)
#     coords = np.array(coords)
#
#     # Step 1: Compute the center of mass (COM)
#     center_of_mass = np.average(coords, axis=0, weights=mass)
#     shifted_coords = coords - center_of_mass  # Shifted coordinates
#
#     # Step 2: Compute the moment of inertia tensor
#     moi_tensor = np.zeros((3, 3))
#
#     for k in range(len(mass)):  # Loop over atoms
#         x, y, z = shifted_coords[k]  # Relative to COM
#         moi_tensor[0, 0] += mass[k] * (y ** 2 + z ** 2)  # Ixx
#         moi_tensor[1, 1] += mass[k] * (x ** 2 + z ** 2)  # Iyy
#         moi_tensor[2, 2] += mass[k] * (x ** 2 + y ** 2)  # Izz
#
#         moi_tensor[0, 1] -= mass[k] * x * y  # Ixy
#         moi_tensor[0, 2] -= mass[k] * x * z  # Ixz
#         moi_tensor[1, 2] -= mass[k] * y * z  # Iyz
#
#     # Since the inertia tensor is symmetric
#     moi_tensor[1, 0] = moi_tensor[0, 1]
#     moi_tensor[2, 0] = moi_tensor[0, 2]
#     moi_tensor[2, 1] = moi_tensor[1, 2]
#
#     # Step 3: Compute principal moments of inertia (eigenvalues)
# moments_of_inertia_principal_axes =
# np.linalg.eigvalsh(moi_tensor) # Sorted eigenvalues
#
#     return moments_of_inertia_principal_axes, moi_tensor

# def calculate_moments_of_inertia(mass, coords):
# """Calculate the moment of inertia
# tensor and principal moments of inertia.
#
#     Parameters:
# - mass (list or np.array): Atomic
# masses corresponding to each coordinate.
#     - coords (list or np.array): Nx3 array of atomic coordinates.
#
#     Returns:
# - moments_of_inertia_principal_axes
# (np.array): Sorted eigenvalues of moi_tensor.
#     - moi_tensor (np.array): 3x3 moment of inertia tensor.
#     """
#     # Convert inputs to NumPy arrays
# mass = np.array(mass).reshape(-1, 1) #
# Ensure column vector for broadcasting
#     coords = np.array(coords)
#
#     # Compute center of mass (COM)
#     center_of_mass = np.average(coords, axis=0, weights=mass.flatten())
# shifted_coords = coords - center_of_mass
# # Shift coordinates to COM frame
#
#     # Compute squared distances (x², y², z²)
#     r2 = np.sum(shifted_coords ** 2, axis=1, keepdims=True)  # Shape (N,1)
#
#     # Compute moment of inertia tensor using vectorized operations
# moi_tensor = np.diag(np.sum(mass * (r2
# - shifted_coords ** 2), axis=0)) - \
#                  (mass * shifted_coords).T @ shifted_coords
#
#     print(f'moi_tensor: {moi_tensor}')
#
#     evals, evecs = np.linalg.eigh(moi_tensor)  # Eigenvalues and eigenvectors
# # Instead of returning evecs.T as in ASE,
# we return evecs directly, as in Gaussian
#     return moi_tensor, evals, evecs


def calculate_moments_of_inertia(mass, coords):
    """
    Calculate the moment of inertia tensor and principal moments of inertia.

    Computes the moment of inertia tensor for a molecular system and
    determines the principal moments of inertia through eigenvalue
    decomposition. Essential for rotational analysis and thermochemical
    property calculations.

    Parameters
    ----------
    mass : array-like
        Atomic masses corresponding to each coordinate. Must have same
        length as coords array.
    coords : array-like
        Nx3 array of atomic coordinates in Cartesian space.

    Returns
    -------
    moi_tensor : np.ndarray
        3x3 moment of inertia tensor about the center of mass.
    evals : np.ndarray
        Principal moments of inertia (eigenvalues) sorted in ascending order.
    evecs : np.ndarray
        Principal axes (eigenvectors) as row vectors, transposed from
        NumPy's column format for compatibility with ASE conventions.
    """
    # Convert inputs to NumPy arrays
    mass = np.array(mass)
    coords = np.array(coords)

    # Step 1: Compute the center of mass (COM)
    center_of_mass = np.average(coords, axis=0, weights=mass)
    shifted_coords = coords - center_of_mass  # Shift coordinates to COM frame

    # Step 2: Compute the moment of inertia tensor
    moi_tensor = np.zeros((3, 3))

    for k in range(len(mass)):  # Loop over atoms
        x, y, z = shifted_coords[k]  # Relative to COM
        moi_tensor[0, 0] += mass[k] * (y**2 + z**2)  # Ixx
        moi_tensor[1, 1] += mass[k] * (x**2 + z**2)  # Iyy
        moi_tensor[2, 2] += mass[k] * (x**2 + y**2)  # Izz

        moi_tensor[0, 1] -= mass[k] * x * y  # Ixy
        moi_tensor[0, 2] -= mass[k] * x * z  # Ixz
        moi_tensor[1, 2] -= mass[k] * y * z  # Iyz

    # Since the inertia tensor is symmetric
    moi_tensor[1, 0] = moi_tensor[0, 1]
    moi_tensor[2, 0] = moi_tensor[0, 2]
    moi_tensor[2, 1] = moi_tensor[1, 2]

    # Step 3: Compute principal moments of inertia (eigenvalues)
    evals, evecs = np.linalg.eigh(moi_tensor)
    # Eigenvalues and eigenvectors
    # NumPy’s np.linalg.eigh returns the eigenvectors as columns in a matrix
    # so transpose to row vectors as in ASE
    return moi_tensor, evals, evecs.transpose()


# Tolerances used to choose the canonical frame. They are much larger than the
# rounding noise of parsed coordinates (~1e-6 Å), so that noise does not decide
# which rule applies.
_DEGENERACY_TOL = 1e-2  # relative gap below which two moments count as equal
_ON_AXIS_TOL = 1e-2  # distance from an axis for an atom to lie on it (Å)
_EQUAL_DISTANCE_TOL = 1e-3  # difference for two distances to be equal (Å)
_LINEAR_TOL = 1e-4  # largest offset from z in a linear molecule (Å)
_FLOAT_TOL = 1e-9  # so that a difference of exactly a tolerance passes (Å)
_FRAME_TIE_TOL = 1e-5  # difference for two frames to look the same


def _frame_from_axes(z_axis, y_direction):
    """Return a right-handed frame, with x, y and z as rows.

    ``y_direction`` only needs a component perpendicular to ``z_axis``.
    """
    y_axis = y_direction - (y_direction @ z_axis) * z_axis
    y_axis = y_axis / np.linalg.norm(y_axis)
    return np.array([np.cross(y_axis, z_axis), y_axis, z_axis])


def _perpendicular_offsets(positions, axis):
    """Return each position's offset from an axis, and its length."""
    offsets = positions - np.outer(positions @ axis, axis)
    return offsets, np.linalg.norm(offsets, axis=1)


def _y_direction(offset, z_axis):
    """Return an atom's offset from z, or any perpendicular if it is on z."""
    if np.linalg.norm(offset) <= _LINEAR_TOL:
        return np.eye(3)[np.argmin(np.abs(z_axis))]
    return offset


def _top_atom_on_axis(masses, positions, axis):
    """Describe the atom that defines the upward direction of an axis.

    This is the heaviest atom on the axis away from the centre of mass, and
    the farthest of them if several are equally heavy.

    Returns
    -------
    tuple or None
        Its mass, its distance from the centre of mass, and the sign that
        points the axis to it: both signs if equivalent atoms lie at the two
        ends. None if no atom lies on the axis.
    """
    heights = positions @ axis
    offsets = np.linalg.norm(positions - np.outer(heights, axis), axis=1)
    on_axis = (offsets <= _ON_AXIS_TOL) & (np.abs(heights) > _ON_AXIS_TOL)
    if not on_axis.any():
        return None
    mass = masses[on_axis].max()
    heights = heights[on_axis & (masses == mass)]
    distance = np.abs(heights).max()
    farthest = heights[np.abs(heights) >= distance - _EQUAL_DISTANCE_TOL]
    signs = [sign for sign in (1, -1) if (sign * farthest > 0).any()]
    return mass, distance, signs


def _frames_for_equal_moments(masses, positions, unique_axis=None):
    """Right-handed frames for a molecule with equal principal moments.

    The principal axes with equal moments are arbitrary, so atoms define the
    axes instead. Equivalent atoms give several frames.

    ``unique_axis`` is the principal axis of a symmetric or linear top whose
    moment differs from the other two; it is None for a spherical top.
    """
    top_atom = None
    if unique_axis is not None:
        top_atom = _top_atom_on_axis(masses, positions, unique_axis)
    if top_atom is not None:
        z_axes = [sign * unique_axis for sign in top_atom[2]]
    else:
        distances = np.linalg.norm(positions, axis=1)
        farthest = distances >= distances.max() - _EQUAL_DISTANCE_TOL
        z_axes = positions[farthest] / distances[farthest, None]

    frames = []
    for z_axis in z_axes:
        offsets, distances = _perpendicular_offsets(positions, z_axis)
        if distances.max() <= _LINEAR_TOL:
            # Linear molecule: any direction perpendicular to z will do.
            y_directions = offsets[:1]
        else:
            y_directions = offsets[
                (distances >= distances.max() - _EQUAL_DISTANCE_TOL)
                & (distances > _LINEAR_TOL)
            ]
        frames.extend(
            _frame_from_axes(z_axis, _y_direction(y, z_axis))
            for y in y_directions
        )
    return frames


def _principal_axes_with_atom_on_z(masses, positions, axes):
    """Reorder distinct principal axes so that atoms on one of them lie on z.

    ``axes`` holds the principal axes as rows, by ascending moment. The axis
    with the heaviest atom becomes z, and the other two become y and x, by
    ascending moment.

    Returns
    -------
    tuple
        The axes as rows x, y, z, and the allowed signs of z. Without atoms
        on any axis, the axes are unchanged and the signs are None.
    """
    best = None
    for i, axis in enumerate(axes):
        top_atom = _top_atom_on_axis(masses, positions, axis)
        if top_atom is None:
            continue
        mass, distance, signs = top_atom
        if (
            best is None
            or mass > best[0]
            or (mass == best[0] and distance > best[1] + _EQUAL_DISTANCE_TOL)
        ):
            best = mass, distance, signs, i
    if best is None:
        return axes, None
    _, _, z_signs, z_index = best
    y_index, x_index = (i for i in range(3) if i != z_index)
    return axes[[x_index, y_index, z_index]], z_signs


def _right_handed_frames(masses, positions, axes, z_signs, moment_tol):
    """Point each principal axis to the side with the positive third moment.

    ``z_signs`` replaces this rule for z if atoms on z define its direction.
    An axis whose third moment is zero by symmetry may point either way, so
    several right-handed frames can result.
    """
    third_moments = masses @ (positions @ axes.T) ** 3
    scale = masses @ np.linalg.norm(positions, axis=1) ** 3
    choices = [
        (np.sign(moment),) if abs(moment) > moment_tol * scale else (1, -1)
        for moment in third_moments
    ]
    reversible = [0, 1, 2]
    if z_signs is not None:
        choices[2] = z_signs
        reversible = [0, 1]

    handedness = np.linalg.det(axes)
    signs = [
        np.array(combination)
        for combination in itertools.product(*choices)
        if np.prod(combination) * handedness > 0
    ]
    if not signs:
        # Every sign is fixed, but the frame is left-handed.
        weakest = min(reversible, key=lambda i: abs(third_moments[i]))
        signs = [np.array([choice[0] for choice in choices])]
        signs[0][weakest] *= -1
    return [axis_signs[:, None] * axes for axis_signs in signs]


def _select_frame(masses, positions, frames):
    """Choose one of the candidate frames from the geometry alone.

    The frames are compared by sums of x^a y^b z^c over the atoms, which do
    not depend on the atom order. The sum that differs most between the frames
    decides, so that a nearly symmetric molecule is not decided by noise.
    Frames that agree on all sums are related by a symmetry of the molecule
    and give the same geometry.
    """
    if len(frames) == 1:
        return frames[0]
    # Light atoms must count too, but elements must stay distinguishable.
    weights = 1.0 + masses / masses.max()
    scaled = positions / np.linalg.norm(positions, axis=1).max()
    coords = np.einsum("fij,nj->fni", np.array(frames), scaled)
    sums = np.array(
        [
            np.prod(coords**exponents, axis=2) @ weights
            for exponents in itertools.product(range(7), repeat=3)
            if 1 <= sum(exponents) <= 6
        ]
    )
    remaining = np.arange(len(frames))
    while len(remaining) > 1:
        values = sums[:, remaining]
        spreads = np.ptp(values, axis=1)
        if spreads.max() <= _FRAME_TIE_TOL:
            break
        # The first of equally large spreads, which symmetry can cause.
        deciding = np.argmax(spreads >= 0.999 * spreads.max())
        lowest_kept = values[deciding].max() - 0.01 * spreads[deciding]
        remaining = remaining[values[deciding] >= lowest_kept]
    return frames[remaining[0]]


def canonicalize_positions(masses, coords, moment_tol=1e-5):
    """Compute deterministic canonical atomic positions.

    Molecules that can be overlaid by translation and rotation get the same
    canonical geometry, whatever their symmetry and atom order. Mirror images
    stay distinct.

    Algorithm
    ---------
    1. Translate the coordinates so that the centre of mass is at the origin.
    2. Rotate coordinates into the principal-axes frame obtained from the
       moment-of-inertia tensor (eigenvalues sorted in ascending order), with
       two changes that also cover symmetric molecules:

       - If atoms lie on a principal axis with a moment of its own, that axis
         is z. The remaining axis with the smaller moment is y. Linear
         molecules therefore lie along z.
       - Principal axes with equal moments are arbitrary, so atoms define
         them. If no atom lies on an axis with a moment of its own, the atom
         farthest from the centre of mass is on +z (e.g. methane, SF6,
         benzene). The atom farthest from z is then on the +y side of the yz
         plane.

    3. Apply a deterministic sign convention to each principal axis so that the
       result is unique. The heaviest atom on z, other than one at the centre
       of mass, points up: N of ammonia and O of water are above the centre of
       mass, with the lone pairs up and the hydrogens below. Other axes point
       to the side with the positive third moment.
    4. Enforce a right-handed coordinate system: with z up and y to the right,
       x points to the front. If all signs are fixed but give a left-handed
       frame, the axis with the smallest third moment is reversed.

    Symmetry can leave several frames after these steps, e.g. one for each
    hydrogen of methane, or for each sign of an axis whose third moment is zero
    in a molecule with a centre of inversion. One is then chosen by comparing
    the geometries they give, see _select_frame.

    Notes
    -----
    - Atoms related by symmetry may be exchanged between two results, so
      compare them without regard to the order of equal atoms.
    - The rules use tolerances, so a molecule right at one of them (e.g. two
      moments that differ by 1 %) can still be sensitive to coordinate noise.

    Parameters
    ----------
    masses : array-like
        Atomic masses, shape (N,).
    coords : array-like
        Cartesian coordinates, shape (N, 3).
    moment_tol : float, optional
        Tolerance for treating a mass-weighted third moment as zero, relative
        to that of the distances from the centre of mass (default 1e-5).

    Returns
    -------
    canonical : np.ndarray
        Canonical coordinates, shape (N, 3), in the input atom order.
    """
    masses = np.asarray(masses, dtype=float)
    coords = np.asarray(coords, dtype=float)

    # --- Step 1: translate to centre of mass ----------------------------
    com = np.average(coords, axis=0, weights=masses)
    shifted = coords - com

    # --- Edge case: single atom, or all atoms at the same point ---------
    if np.linalg.norm(shifted, axis=1).max() < 1e-14:
        return shifted

    # --- Step 2: compute principal-axes frame ---------------------------
    _, evals, evecs_rows = calculate_moments_of_inertia(masses, coords)
    lower_equal, upper_equal = np.diff(evals) <= _DEGENERACY_TOL * evals[-1]

    if lower_equal or upper_equal:
        # Atoms define the axes, including steps 3 and 4.
        if lower_equal and upper_equal:
            unique_axis = None
        else:
            unique_axis = evecs_rows[2] if lower_equal else evecs_rows[0]
        frames = _frames_for_equal_moments(masses, shifted, unique_axis)
    else:
        axes, z_signs = _principal_axes_with_atom_on_z(
            masses, shifted, evecs_rows
        )
        # --- Steps 3 and 4: sign convention, right-handed system --------
        frames = _right_handed_frames(
            masses, shifted, axes, z_signs, moment_tol
        )

    return shifted @ _select_frame(masses, shifted, frames).T


def _overlay_matched_atoms(positions, others, order, tolerance):
    """Overlay others[order] on positions; return the rotation or None."""
    matched = others[order]
    limit = tolerance + _FLOAT_TOL
    # The best superposition decides, so that the orientation does not matter.
    fitted, target, rotation, *_ = kabsch_align(matched, positions)
    if np.linalg.norm(fitted - target, axis=1).max() > limit:
        return None
    if np.linalg.norm(matched - positions, axis=1).max() <= limit:
        # Already overlaid.
        return np.eye(3)
    return rotation


def find_overlay(masses, coords, other_masses, other_coords, tolerance=1e-3):
    """Overlay a second molecule on a first, whatever its atom order.

    Mirror images do not overlay. Unlike comparing canonical positions, this
    does not depend on both geometries being given the same canonical frame,
    which a small difference can change.

    Parameters
    ----------
    masses, other_masses : array-like
        Atomic masses, which identify the elements, shape (N,).
    coords, other_coords : array-like
        Cartesian coordinates, shape (N, 3).
    tolerance : float, optional
        Largest distance between two overlaid atoms after the superposition
        with the lowest RMSD (default 1e-3 Å).

    Returns
    -------
    tuple or None
        ``order`` and ``rotation``: atom ``order[i]`` of the second molecule
        lies on atom ``i`` of the first, and ``vectors[order] @ rotation.T``
        turns vectors of the second molecule, such as forces, into the frame
        of the first. The atom order and orientation are kept if they already
        fit. None if the molecules do not overlay.
    """
    masses = np.asarray(masses, dtype=float)
    other_masses = np.asarray(other_masses, dtype=float)
    if not np.array_equal(np.sort(masses), np.sort(other_masses)):
        return None
    coords = np.asarray(coords, dtype=float)
    other_coords = np.asarray(other_coords, dtype=float)
    positions = coords - np.average(coords, axis=0, weights=masses)
    others = other_coords - np.average(
        other_coords, axis=0, weights=other_masses
    )
    distances = np.linalg.norm(positions, axis=1)
    other_distances = np.linalg.norm(others, axis=1)

    # An overlaid atom and the centre of mass may each move by the tolerance,
    # at both ends of a distance.
    margin = 4 * tolerance
    by_distance = np.lexsort((distances, masses))
    other_by_distance = np.lexsort((other_distances, other_masses))
    differences = distances[by_distance] - other_distances[other_by_distance]
    if np.abs(differences).max() > margin:
        return None

    if np.array_equal(masses, other_masses):
        order = np.arange(len(masses))
        rotation = _overlay_matched_atoms(positions, others, order, tolerance)
        if rotation is not None:
            return order, rotation

    # Two atoms fix the orientation: the farthest from the centre of mass and
    # the farthest from the axis through it. Try all atoms of the other
    # molecule that could overlay them.
    first = np.argmax(distances)
    z_axis = positions[first] / distances[first]
    offsets, lengths = _perpendicular_offsets(positions, z_axis)
    second = np.argmax(lengths)
    frame = _frame_from_axes(z_axis, _y_direction(offsets[second], z_axis))
    aligned = positions @ frame.T
    different_element = masses[:, None] != other_masses[None, :]

    first_candidates = np.flatnonzero(
        (other_masses == masses[first])
        & (np.abs(other_distances - distances[first]) <= margin)
        & (other_distances > 0)
    )
    for i in first_candidates:
        z_axis = others[i] / other_distances[i]
        offsets, other_lengths = _perpendicular_offsets(others, z_axis)
        second_candidates = np.flatnonzero(
            (other_masses == masses[second])
            & (np.abs(other_lengths - lengths[second]) <= 2 * margin)
        )
        for j in second_candidates:
            frame = _frame_from_axes(z_axis, _y_direction(offsets[j], z_axis))
            other_aligned = others @ frame.T
            separations = np.linalg.norm(
                aligned[:, None] - other_aligned[None, :], axis=2
            )
            separations[different_element] = np.inf
            order = np.argmin(separations, axis=1)
            if len(np.unique(order)) != len(order):
                continue
            rotation = _overlay_matched_atoms(
                positions, others, order, tolerance
            )
            if rotation is not None:
                return order, rotation
    return None


def calculate_voronoi_dirichlet_occupied_volume(
    coords, radii, dispersion=None
):
    """
    Estimate the occupied volume of a molecule using Voronoi-Dirichlet method,
    scaled by atomic radii to ensure a physically reasonable result.

    Uses scipy for Voronoi tessellation. Mirror images of all atoms are added
    across the faces, edges, and corners of the bounding box to ensure all
    Voronoi cells are bounded. For each atom, the occupied contribution is the
    minimum of its atomic sphere volume and its Voronoi cell volume.

    Parameters:
    - coords (list or np.array): Nx3 array of atomic coordinates.
    - radii (list or np.array): Atomic radii corresponding to each coordinate.
    - dispersion (float, optional): Padding extent used to construct the
      bounding box for Voronoi tessellation. When provided, this sets how far
      the mirrored bounding box extends beyond the molecule; when omitted or
      None, the maximum atomic radius is used as the padding. Larger values
      produce bigger cells for edge atoms, which can reduce their contribution.

    Returns:
    - occupied_volume (float): Estimated physically occupied volume.
      Atoms whose Voronoi cells remain unbounded after mirroring are excluded
      from the sum; in practice this should not occur for typical molecules.
    """
    from scipy.spatial import ConvexHull, Voronoi

    coords = np.array(coords)
    radii = np.array(radii)

    if len(coords) != len(radii):
        raise ValueError("Number of coordinates must match number of radii.")
    if coords.shape[1] != 3:
        raise ValueError("Coordinates must be 3D (Nx3 array).")

    # Use dispersion as bounding box padding when provided; fall back to the
    # maximum atomic radius for a tight, physically meaningful box
    padding = dispersion if dispersion is not None else np.max(radii)
    box_min = np.min(coords, axis=0) - padding
    box_max = np.max(coords, axis=0) + padding

    # Add mirror images of all atoms across each face, edge, and corner of the
    # bounding box to ensure all Voronoi cells are bounded within the box
    all_coords = [coords]
    for di in [-1, 0, 1]:
        for dj in [-1, 0, 1]:
            for dk in [-1, 0, 1]:
                if di == 0 and dj == 0 and dk == 0:
                    continue
                mirror = coords.copy()
                for axis, (offset, box_lo, box_hi) in enumerate(
                    zip([di, dj, dk], box_min, box_max)
                ):
                    if offset == -1:
                        mirror[:, axis] = 2 * box_lo - mirror[:, axis]
                    elif offset == 1:
                        mirror[:, axis] = 2 * box_hi - mirror[:, axis]
                all_coords.append(mirror)

    all_points = np.vstack(all_coords)

    try:
        vor = Voronoi(all_points)
    except Exception as e:
        raise RuntimeError(f"Voronoi-Dirichlet tessellation failed: {e}")

    n = len(coords)
    occupied_volume = 0.0
    for i in range(n):
        region_idx = vor.point_region[i]
        region = vor.regions[region_idx]

        # Skip atoms whose cell is still open (contains vertex at infinity)
        if -1 in region or not region:
            continue

        vertices = vor.vertices[region]
        try:
            hull = ConvexHull(vertices)
            cell_volume = hull.volume
        except Exception:
            continue

        atomic_volume = (4 / 3) * np.pi * radii[i] ** 3

        # We cannot occupy more than the atomic volume
        occupied_volume += min(atomic_volume, cell_volume)

    return occupied_volume


def calculate_molecular_volume_vdp(coordinates, vdw_radii, dummy_points=True):
    """
    Calculate the molecular volume using Voronoi-Dirichlet polyhedra (VDP),
    approximating volume within van der Waals spheres by tetrahedral clipping.

    Parameters:
    coordinates : array-like, shape (n_atoms, 3)
    vdw_radii : array-like, shape (n_atoms,)
    dummy_points : bool

    Returns:
    float : Molecular volume in Å³
    """
    import numpy as np
    from scipy.spatial import Delaunay, Voronoi

    coordinates = np.array(coordinates)
    vdw_radii = np.array(vdw_radii)

    if coordinates.shape[0] != vdw_radii.shape[0]:
        raise ValueError("Mismatch between coordinates and radii.")
    if coordinates.shape[1] != 3:
        raise ValueError("Coordinates must be 3D.")

    original_coordinates = np.array(coordinates)
    original_radii = np.array(vdw_radii)
    n_atoms = original_coordinates.shape[0]
    coordinates = original_coordinates.copy()
    vdw_radii = original_radii.copy()

    # Add dummy points if needed
    if n_atoms < 4 and dummy_points:
        center = np.mean(coordinates, axis=0)
        dummy_distance = 10.0
        dummy_offsets = dummy_distance * np.array(
            [[1, 1, 1], [-1, -1, 1], [-1, 1, -1], [1, -1, -1]]
        )
        dummy_coords = center + dummy_offsets
        coordinates = np.vstack([coordinates, dummy_coords])
        vdw_radii = np.append(vdw_radii, [1e10] * 4)

    try:
        vor = Voronoi(coordinates)
    except Exception as e:
        raise RuntimeError(f"Voronoi tessellation failed: {e}")

    molecular_volume = 0.0
    n_original_atoms = n_atoms

    for i in range(n_original_atoms):
        region_idx = vor.point_region[i]
        region = vor.regions[region_idx]

        if -1 in region or not region:
            continue

        vertices = vor.vertices[region]
        if len(vertices) < 4:
            continue  # Cannot form a volume

        try:
            tri = Delaunay(vertices)
        except ValueError:
            continue  # Skip malformed regions

        atom_center = coordinates[i]
        vdw_radius = vdw_radii[i]
        vdw_radius2 = vdw_radius**2

        cell_volume = 0.0
        for simplex in tri.simplices:
            tetra = vertices[simplex]
            centroid = np.mean(tetra, axis=0)
            if np.sum((centroid - atom_center) ** 2) <= vdw_radius2:
                v1, v2, v3, v4 = tetra
                vol = abs(np.dot(v1 - v4, np.cross(v2 - v4, v3 - v4))) / 6.0
                cell_volume += vol

        molecular_volume += cell_volume

    return molecular_volume


def calculate_crude_occupied_volume(coords, radii):
    """
    Calculate the occupied volume of a molecule as the sum of atomic volumes.

    Parameters:
    - coords (list or np.array): Nx3 array of atomic coordinates.
    - radii (list or np.array): Atomic radii corresponding to each coordinate.

    Returns:
    - occupied_volume (float): Total occupied volume of the molecule.
    Ignores overlaps between atoms and gives
    an upper bound to true occupied volumes.
    """
    coords = np.array(coords)
    radii = np.array(radii)

    # Volume of a sphere: (4/3) * pi * r^3
    volumes = (4 / 3) * np.pi * np.power(radii, 3)
    occupied_volume = np.sum(volumes)

    return occupied_volume


def calculate_vdw_volume(coords, radii):
    """
    Calculate VDW volume from atomic coordinates and VDW radii using pairwise
    overlap correction.

    Uses the sum of spherical volumes minus pairwise overlap corrections.
    The overlap volume between two spheres with radii r_i and r_j at distance d
    is computed using the exact lens-shaped intersection formula derived from
    spherical cap volumes:

        V_overlap = π(r_i + r_j - d)² × [d² +
        2d(r_i + r_j) - 3(r_i - r_j)²] / (12d)

    Parameters
    ----------
    coords : list or array-like
        List of [x, y, z] coordinates in Ångstroms for each atom.
    radii : list or array-like
        List of VDW radii in Ångstroms for each atom.

    Returns
    -------
    float
        Volume in cubic Ångstroms (Å³).

    Limitations
    -----------
    This method only corrects for pairwise (two-body) overlaps and does not
    account for higher-order overlaps (three or more spheres overlapping at
    the same point). For densely packed molecules, this leads to overcounting
    of the overlap correction, resulting in underestimated volumes.

    For example, if spheres A, B, and C all overlap at a common region:
    - The pairwise method subtracts the A-B, B-C, and A-C overlaps
    - But the triple-overlap region (where all three meet) gets subtracted
      three times instead of once
    - This causes the calculated volume to be smaller than the true volume

    For more accurate volume calculations on complex molecules, consider using
    ``calculate_grid_vdw_volume()`` which uses numerical grid integration
    and correctly handles all overlap orders.

    See Also
    --------
    calculate_grid_vdw_volume : Grid-based volume calculation (more accurate)
    calculate_crude_occupied_volume : Sum of spheres without overlap correction
    """
    if len(coords) != len(radii):
        raise ValueError("Number of coordinates must match number of radii")

    # Calculate individual sphere volumes
    volume = 0.0
    for radius in radii:
        volume += (4 / 3) * math.pi * (radius**3)

    # Overlap correction using the exact lens-shaped intersection formula
    overlap_volume = 0.0
    for i in range(len(coords)):
        for j in range(i + 1, len(coords)):
            # Calculate distance between atoms i and j
            x1, y1, z1 = coords[i]
            x2, y2, z2 = coords[j]
            d = math.sqrt((x2 - x1) ** 2 + (y2 - y1) ** 2 + (z2 - z1) ** 2)
            r_i, r_j = radii[i], radii[j]
            sum_radii = r_i + r_j
            diff_radii = r_i - r_j

            # Check for overlap
            if d < sum_radii and d > 0:
                # Check if one sphere is completely inside the other
                if d <= abs(diff_radii):
                    # Smaller sphere is completely inside the larger
                    overlap = (4 / 3) * math.pi * min(r_i, r_j) ** 3
                else:
                    # Partial overlap: use exact
                    # lens-shaped intersection formula
                    # V = π(r_i + r_j - d)² × [d² + 2d(r_i
                    # + r_j) - 3(r_i - r_j)²] / (12d)
                    overlap = (
                        math.pi
                        * (sum_radii - d) ** 2
                        * (d**2 + 2 * d * sum_radii - 3 * diff_radii**2)
                    ) / (12 * d)
                overlap_volume += overlap

    return volume - overlap_volume


def calculate_grid_vdw_volume(coords, radii, grid_spacing=0.2):
    """
    Calculate VDW volume using grid-based numerical integration.

    This method places the molecule in a 3D grid and counts grid points
    that fall inside any atomic VDW sphere. This approach correctly handles
    all orders of atomic overlaps (pairwise, triple, etc.) and provides
    more accurate volume estimates for complex molecules.

    This implementation is similar in concept
    to RDKit's DoubleCubicLatticeVolume
    algorithm, which also uses grid-based integration for molecular volume
    calculation.

    Parameters
    ----------
    coords : list or array-like
        List of [x, y, z] coordinates in Ångstroms for each atom.
    radii : list or array-like
        List of VDW radii in Ångstroms for each atom.
    grid_spacing : float, optional
        Spacing between grid points in Ångstroms. Smaller values give more
        accurate results but increase computation time. Default is 0.2 Å,
        which provides a good balance between accuracy and speed.

    Returns
    -------
    float
        Volume in cubic Ångstroms (Å³).

    Notes
    -----
    The algorithm works as follows:
    1. Create a bounding box around the molecule with padding equal to the
       maximum VDW radius
    2. Generate a regular 3D grid of points within the bounding box
    3. For each grid point, check if it falls inside any atomic VDW sphere
    4. Count the number of points inside and multiply by the volume per
       grid point (grid_spacing³)

    The accuracy depends on grid_spacing:
    - 0.2 Å: Good balance of accuracy and speed (default)
    - 0.1 Å: Higher accuracy, ~8x slower
    - 0.5 Å: Faster but less accurate

    See Also
    --------
    calculate_vdw_volume : Analytical pairwise overlap method (faster but
        less accurate for complex molecules)

    Examples
    --------
    >>> coords = [[0, 0, 0], [1.5, 0, 0]]
    >>> radii = [1.7, 1.2]
    >>> vol = calculate_grid_vdw_volume(coords, radii)
    """
    coords = np.array(coords)
    radii = np.array(radii)

    if len(coords) != len(radii):
        raise ValueError("Number of coordinates must match number of radii")

    if len(coords) == 0:
        return 0.0

    # Determine bounding box with padding
    max_radius = np.max(radii)
    min_coords = np.min(coords, axis=0) - max_radius
    max_coords = np.max(coords, axis=0) + max_radius

    # Generate grid points using meshgrid for vectorized operations
    x_range = np.arange(
        min_coords[0], max_coords[0] + grid_spacing, grid_spacing
    )
    y_range = np.arange(
        min_coords[1], max_coords[1] + grid_spacing, grid_spacing
    )
    z_range = np.arange(
        min_coords[2], max_coords[2] + grid_spacing, grid_spacing
    )

    # Create 3D meshgrid and reshape to (N, 3) array of all grid points
    xx, yy, zz = np.meshgrid(x_range, y_range, z_range, indexing="ij")
    grid_points = np.column_stack([xx.ravel(), yy.ravel(), zz.ravel()])

    # For each atom, compute squared distances from all grid points
    # and check if any grid point is inside the atom's VDW sphere
    radii_sq = radii**2
    inside_any = np.zeros(len(grid_points), dtype=bool)

    for i in range(len(coords)):
        # Squared distances from atom i to all grid points
        diff = grid_points - coords[i]
        dist_sq = np.sum(diff**2, axis=1)
        inside_any |= dist_sq <= radii_sq[i]

    # Count points inside and compute volume
    points_inside = np.sum(inside_any)
    volume_per_point = grid_spacing**3
    return points_inside * volume_per_point


def clean_rotational_constants_by_geometry(
    rotational_constants,
    mode="physical",
    linear_rel_tol=1e-4,
    linear_abs_tol=1e-6,
    zero_abs_tol=1e-12,
    quasi_linear_ratio=1e4,
    return_status=False,
):
    """Clean Gaussian-style rotational constants without changing units.

    Gaussian prints rotational constants as ``A, B, C`` on lines such as::

        Rotational constants (GHZ):   A   B   C

    For ordinary nonlinear molecules, three finite constants are printed.
    For linear and quasi-linear molecules, Gaussian may instead print an
    overflow token such as ``*************`` for the axial constant, a huge
    finite axial constant, or ``0.0`` for the axial constant while still
    printing two perpendicular constants. Physically, only one perpendicular
    rotational constant is meaningful for a linear rotor.

    This helper supports two modes:

    ``mode="gaussian"``
        Preserve Gaussian's printed values exactly, except that overflow
        tokens should already have been converted to ``np.inf`` by the parser.
        Here ``np.inf`` is only a sentinel for an overflowed/unknown printed
        value; it is not a true known physical infinity.

    ``mode="physical"``
        Collapse effectively linear or quasi-linear ``[A, B, C]`` triples to a
        single perpendicular constant ``[B_perp]`` while keeping nonlinear
        triples unchanged.

    Units are preserved. For Gaussian output this usually means GHz, but this
    utility performs no unit conversion and can be used with any consistent
    units.

    Parameters
    ----------
    rotational_constants : array-like
        Rotational constants in Gaussian order ``A, B, C`` or an already
        cleaned single-value linear-rotor representation.
    mode : {"gaussian", "physical"}, optional
        Cleanup mode. ``"gaussian"`` preserves the parsed values; ``"physical"``
        applies linear/quasi-linear cleanup rules.
    linear_rel_tol : float, optional
        Relative tolerance for deciding whether ``B`` and ``C`` are close.
    linear_abs_tol : float, optional
        Absolute tolerance for deciding whether ``B`` and ``C`` are close, in
        the same units as ``rotational_constants``.
    zero_abs_tol : float, optional
        Absolute tolerance for deciding whether the axial constant ``A`` is
        effectively zero.
    quasi_linear_ratio : float, optional
        If ``A / B_perp`` exceeds this value and ``B``/``C`` are collapsible,
        the rotor is treated as quasi-linear in physical mode.
    return_status : bool, optional
        If ``True``, also return a status string describing how the values were
        interpreted.

    Returns
    -------
    np.ndarray
        Cleaned rotational constants in the same units as the input.
    tuple[np.ndarray, str]

        Always returned as ``(cleaned_constants, status)``.
        The status is one of
        ``"gaussian"``, ``"gaussian_overflow"``, ``"linear"``,
        ``"quasi_linear"``, ``"nonlinear"``, or ``"unknown"``.

    """

    vals = np.asarray(rotational_constants, dtype=float)

    if mode == "gaussian":
        status = "gaussian_overflow" if np.isinf(vals).any() else "gaussian"
        cleaned = vals.copy()
    elif mode != "physical":
        raise ValueError(
            f"Unsupported rotational-constant cleanup mode: {mode!r}."
        )
    elif vals.size == 1:
        cleaned = vals.copy()
        status = "linear"
    elif vals.size != 3:
        cleaned = vals.copy()
        status = "unknown"
    else:
        A, B, C = vals
        if not (np.isfinite(B) and np.isfinite(C)):
            cleaned = vals.copy()
            status = "unknown"
        elif np.isinf(A):
            if B == C:
                cleaned = np.array([C], dtype=float)
                status = "linear"
            elif np.isclose(
                B,
                C,
                rtol=linear_rel_tol,
                atol=linear_abs_tol,
            ):
                cleaned = np.array([0.5 * (B + C)])
                status = "linear"
            else:
                cleaned = vals.copy()
                status = "nonlinear"
        else:
            if B == C:
                B_perp = C
                bc_collapsible = True
            elif np.isclose(
                B,
                C,
                rtol=linear_rel_tol,
                atol=linear_abs_tol,
            ):
                B_perp = 0.5 * (B + C)
                bc_collapsible = True
            else:
                cleaned = vals.copy()
                status = "nonlinear"
                bc_collapsible = False

            if bc_collapsible:
                axial_zero = np.isfinite(A) and abs(A) <= zero_abs_tol
                axial_huge = (
                    np.isfinite(A)
                    and A > 0.0
                    and B_perp > 0.0
                    and A / B_perp > quasi_linear_ratio
                )
                if axial_zero:
                    cleaned = np.array([B_perp], dtype=float)
                    status = "linear"
                elif axial_huge:
                    cleaned = np.array([B_perp], dtype=float)
                    status = "quasi_linear"
                else:
                    cleaned = vals.copy()
                    status = "nonlinear"

    logger.debug(f"Cleaned rotational constants: {cleaned}, status: {status}")
    if return_status:
        return cleaned, status
    return cleaned
