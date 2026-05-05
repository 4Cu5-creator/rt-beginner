"""
Project 5: HEALPix Sky Pixelization & Ray Directions
Demonstrates:
  - How Npix = 12 * NSIDE^2 pixels tile the sphere with equal area
  - query_disc to find pixels inside a cone (like a ray bundle)
  - pix2ang to convert pixel indices to ray direction vectors
  - RING vs NESTED ordering
  - Effect of NSIDE on angular resolution

This is the angular discretization used by Enzo+Moray for ray tracing.
"""
import numpy as np
import healpy as hp
import matplotlib.pyplot as plt
import os

os.makedirs("outputs", exist_ok=True)

# --- 1. NSIDE table ---
print("NSIDE table:")
print(f"{'NSIDE':>8}  {'Npix':>10}  {'Pixel area (deg²)':>20}")
for nside in [1, 2, 4, 8, 16, 32, 64, 128]:
    npix = hp.nside2npix(nside)
    area_deg2 = (4 * np.pi * (180 / np.pi) ** 2) / npix
    print(f"{nside:>8}  {npix:>10}  {area_deg2:>20.2f}")

# --- 2. Create sky map with a 30° cone around north pole ---
NSIDE = 16
NPIX = hp.nside2npix(NSIDE)
north_pole = np.array([0.0, 0.0, 1.0])
cone_half_angle = np.radians(30.0)

sky_map = np.zeros(NPIX)
pixels_in_cone = hp.query_disc(NSIDE, north_pole, cone_half_angle, nest=False)
sky_map[pixels_in_cone] = 1.0

print(f"\nNSIDE={NSIDE}: {NPIX} total pixels, {len(pixels_in_cone)} inside 30° cone")

fig = plt.figure(figsize=(14, 9))

# Mollweide projection of the cone
plt.subplot(2, 3, 1)
hp.mollview(
    sky_map,
    title=f"30° cone, NSIDE={NSIDE} ({NPIX} px)",
    cmap="Blues",
    hold=True,
    notext=True,
)
hp.graticule()

# Effect of NSIDE on resolution
for idx, ns in enumerate([4, 16, 64]):
    npix = hp.nside2npix(ns)
    m = np.zeros(npix)
    cone = hp.query_disc(ns, north_pole, cone_half_angle)
    m[cone] = 1.0
    plt.subplot(2, 3, idx + 2)
    hp.mollview(m, title=f"NSIDE={ns}  ({npix} px)", cmap="Blues", hold=True, notext=True)

# --- 3. Ray directions from HEALPix pixels ---
NSIDE_rays = 1  # 12 rays — one per base pixel (Moray's starting configuration)
NPIX_rays = hp.nside2npix(NSIDE_rays)
theta, phi = hp.pix2ang(NSIDE_rays, np.arange(NPIX_rays))

# Cartesian unit vectors
ray_dirs = np.column_stack([
    np.sin(theta) * np.cos(phi),
    np.sin(theta) * np.sin(phi),
    np.cos(theta),
])

print(f"\nNSIDE=1: {NPIX_rays} ray directions (one per HEALPix base pixel)")
for i, (th, ph, d) in enumerate(zip(theta, phi, ray_dirs)):
    print(f"  ray {i:2d}: theta={np.degrees(th):6.1f}°  phi={np.degrees(ph):6.1f}°  "
          f"dir=({d[0]:+.3f}, {d[1]:+.3f}, {d[2]:+.3f})")

# Verify total solid angle
solid_angle_per_ray = 4 * np.pi / NPIX_rays
total_solid_angle = solid_angle_per_ray * NPIX_rays
print(f"\nSolid angle per ray: {solid_angle_per_ray:.4f} sr")
print(f"Total solid angle: {total_solid_angle:.4f} sr  (should be 4π = {4*np.pi:.4f})")

# Plot ray directions as 3D scatter
ax3d = fig.add_subplot(2, 3, 5, projection="3d")
ax3d.scatter(ray_dirs[:, 0], ray_dirs[:, 1], ray_dirs[:, 2], s=80, c="red", zorder=5)
for d in ray_dirs:
    ax3d.quiver(0, 0, 0, d[0], d[1], d[2], length=0.9, color="steelblue", alpha=0.6)
ax3d.set_title("12 rays (NSIDE=1)\nbase pixel centers", fontsize=9)
ax3d.set_xlim(-1, 1); ax3d.set_ylim(-1, 1); ax3d.set_zlim(-1, 1)

# --- 4. RING vs NESTED ordering comparison for NSIDE=2 ---
ax_ring = fig.add_subplot(2, 3, 6)
nside_demo = 2
npix_demo = hp.nside2npix(nside_demo)
ring_map = np.arange(npix_demo, dtype=float)
# Convert RING indices to NESTED to show the difference
nest_map = hp.ring2nest(nside_demo, ring_map.astype(int)).astype(float)
ax_ring.bar(np.arange(npix_demo) - 0.2, ring_map, width=0.4, label="RING index", alpha=0.7)
ax_ring.bar(np.arange(npix_demo) + 0.2, nest_map, width=0.4, label="NESTED index", alpha=0.7)
ax_ring.set_xlabel("Pixel position")
ax_ring.set_ylabel("Pixel index")
ax_ring.set_title(f"RING vs NESTED ordering (NSIDE={nside_demo})", fontsize=9)
ax_ring.legend(fontsize=8)

plt.suptitle("HEALPix: Equal-area sphere pixelization for ray tracing", fontsize=12)
plt.tight_layout()
plt.savefig("outputs/project5_healpix.png", dpi=150)
print("\nSaved: outputs/project5_healpix.png")
