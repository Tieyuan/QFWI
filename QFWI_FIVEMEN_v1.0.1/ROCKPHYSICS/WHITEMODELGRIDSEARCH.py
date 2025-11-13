import matplotlib.pyplot as plt
import numpy as np
from skimage.transform import resize


def PatchySatWhiteDutta(
    Kdry, MUdry, Kmin, RHOmin, POR, PERM,
    SATfl1, SATfl2, RHOfl1, RHOfl2, Kfl1, Kfl2, VISCfl1, VISCfl2,
    r, fq,
):
    """
    White–Dutta patchy-saturation model (quasi-static, two fluids).

    Parameters
    ----------
    Kdry, MUdry : float
        Dry-rock bulk and shear moduli (Pa).
    Kmin, RHOmin : float
        Mineral bulk modulus (Pa) and mineral density (kg/m^3).
    POR : float
        Porosity (fraction, 0–1).
    PERM : float
        Permeability (m^2).
    SATfl1, SATfl2 : float
        Saturations of fluid-1 (e.g., gas/CO₂) and fluid-2 (e.g., water). Must sum to 1.
    RHOfl1, RHOfl2 : float
        Fluid densities (kg/m^3) for fluid-1 and fluid-2.
    Kfl1, Kfl2 : float
        Fluid bulk moduli (Pa) for fluid-1 and fluid-2.
    VISCfl1, VISCfl2 : float
        Fluid dynamic viscosities (Pa·s) for fluid-1 and fluid-2.
    r : float
        Characteristic patch radius (m).
    fq : float
        Frequency (Hz).

    Returns
    -------
    Bulk : float
        Effective (complex) bulk modulus magnitude (Pa).
    Vp : float
        P-wave velocity (m/s).
    Attn : float
        Attenuation term (1/s) computed from Im(1/Vc). Often used to derive 1/Q.
    RHO : float
        Effective density (kg/m^3).

    Notes
    -----
    - Two alternative attenuation expressions appear in the literature.
      Below, Attn is finally set to `-w * imag(1/Vc)`; the earlier line using
      `w * tan(theta/2) / Vp` is kept for reference but overwritten.
    - This routine follows the commonly used closed-form expressions of
      White (1975) and Dutta & Odé (1979)-style formulations.
    """
    w = 2 * np.pi * fq
    b = r / (SATfl1 ** (1 / 3))

    # Gassmann-type fluid substitutions for each end-member fluid
    K1 = (Kmin - Kdry + POR * Kdry * (Kmin / Kfl1 - 1)) / (1 - POR - Kdry / Kmin + POR * Kmin / Kfl1)
    K2 = (Kmin - Kdry + POR * Kdry * (Kmin / Kfl2 - 1)) / (1 - POR - Kdry / Kmin + POR * Kmin / Kfl2)

    # Coupling terms (White/Dutta)
    R1 = (K1 - Kdry) * (3 * K2 + 4 * MUdry) / (K2 * (3 * K1 + 4 * MUdry) + 4 * MUdry * (K1 - K2) * SATfl1)
    R2 = (K2 - Kdry) * (3 * K1 + 4 * MUdry) / (K2 * (3 * K1 + 4 * MUdry) + 4 * MUdry * (K1 - K2) * SATfl1)

    KA1 = (POR / Kfl1 + (1 - Kdry / Kmin - POR) / Kmin) ** -1
    KA2 = (POR / Kfl2 + (1 - Kdry / Kmin - POR) / Kmin) ** -1

    KE1 = KA1 * (1 - ((Kfl1 * (1 - K1 / Kmin) * (1 - Kdry / Kmin)) / (POR * K1 * (1 - Kfl1 / Kmin))))
    KE2 = KA2 * (1 - ((Kfl2 * (1 - K2 / Kmin) * (1 - Kdry / Kmin)) / (POR * K2 * (1 - Kfl2 / Kmin))))

    a1 = np.sqrt(1j * w * VISCfl1 / (PERM * KE1))
    a2 = np.sqrt(1j * w * VISCfl2 / (PERM * KE2))

    Z1 = (1 - np.exp(-2 * a1 * r)) / ((a1 * r - 1) + (a1 * r + 1) * np.exp(-2 * a1 * r))
    Z2 = (a2 * b + 1) + (a2 * b - 1) * np.exp(2.0 * (b - r) * a2)
    Z2 = Z2 / (((a2 * b + 1) * (a2 * r - 1)) - ((a2 * b - 1) * (a2 * r + 1) * np.exp(2 * a2 * (b - r))))

    W = (3 * 1j * r * PERM * (R1 - R2)) / ((b ** 3) * w * (VISCfl1 * Z1 - VISCfl2 * Z2)) * (KA1 / K1 - KA2 / K2)

    Kinf = (K2 * (3 * K1 + 4 * MUdry) + 4 * MUdry * (K1 - K2) * SATfl1) / (
        (3 * K1 + 4 * MUdry) - 3 * (K1 - K2) * SATfl1
    )
    Bulk = Kinf / (1 - Kinf * W)

    # Effective density and moduli
    RHO = SATfl1 * ((1 - POR) * RHOmin + POR * RHOfl1) + SATfl2 * ((1 - POR) * RHOmin + POR * RHOfl2)
    M = Bulk + 4 * MUdry / 3

    thta = np.arctan(np.imag(M) / np.real(M))
    Vp = np.sqrt(abs(M) / RHO) / np.cos(thta / 2)
    Vc = np.sqrt(M / RHO)

    # Two alternative attenuation forms; the second one is used (last assignment wins)
    Attn = w * np.tan(thta / 2) / Vp
    Attn = -w * np.imag(1 / Vc)

    Bulk = abs(Bulk)
    return Bulk, Vp, Attn, RHO


def read_binary_file(file_path, shape):
    """Read a float32 binary file and reshape to `shape` (row-major/C-order)."""
    with open(file_path, "rb") as f:
        data = np.fromfile(f, dtype=np.float32)
    data = data.reshape(shape)
    return data


def crop_data(data, x_start, x_end, y_start, y_end):
    """Crop a 2D array using x/y index ranges [start:end]."""
    return data[y_start:y_end, x_start:x_end]


def adjust_data(data, min_val, max_val):
    """Clip array values to [min_val, max_val]."""
    adjusted_data = np.where(data < min_val, min_val, data)
    adjusted_data = np.where(adjusted_data > max_val, max_val, adjusted_data)
    return adjusted_data


# --------------------------
# I/O: paths and array shapes
# --------------------------
# NOTE: Replace file paths and shapes to match your data. Shapes are (NY, NX).

# Crop area in index space
x_start, x_end = 0, 101
y_start, y_end = 0, 501

# Velocity (m/s)
file_path1 = "./ex001_c0f_f3.rsf@"  # binary file path
data_shape1 = (501, 101)  # (NY, NX)

data1 = read_binary_file(file_path1, data_shape1)
cropped_data1 = crop_data(data1, x_start, x_end, y_start, y_end)
transposed_data1 = np.transpose(cropped_data1)
adjusted_data1 = adjust_data(transposed_data1, 0, 6000)

# Attenuation-proxy (1/Q or related). Here we clip and invert later if desired.
file_path2 = "./ex001_Qf_f3.rsf@"
data_shape2 = (501, 101)

data2 = read_binary_file(file_path2, data_shape2)
cropped_data2 = crop_data(data2, x_start, x_end, y_start, y_end)
transposed_data2 = np.transpose(cropped_data2)
adjusted_data2 = 1 / adjust_data(transposed_data2, 0, 10000)

# Geological mask (0/1)
file_path = "./ex001_gmask.bin"
data_shape = (501, 101)

data = read_binary_file(file_path, data_shape)
cropped_data = crop_data(data, x_start, x_end, y_start, y_end)
transposed_data = np.transpose(cropped_data)
adjusted_gdata = adjust_data(transposed_data, 0, 1)

# Optional multi-layer masks (from .npy). Values are cast to float for blending/plotting.
mask = np.load("layer1mask.npy")
maskn = np.load("layer2mask.npy")
adjusted_data3 = mask.astype(float)
adjusted_data4 = maskn.astype(float)

# Downsample to speed up the grid search (target image size: NZ=26, NX=126)
# NOTE: skimage.resize outputs float images (range roughly preserved when anti_aliasing=True).
resized_img1 = resize(adjusted_data1, (26, 126), anti_aliasing=True)
resized_img2 = resize(adjusted_data2, (26, 126), anti_aliasing=True)
resized_img3 = resize(adjusted_data3, (26, 126), anti_aliasing=True)
resized_img4 = resize(adjusted_data4, (26, 126), anti_aliasing=True)

adjusted_data1 = resized_img1
adjusted_data2 = resized_img2
adjusted_data3 = resized_img4
adjusted_data4 = resized_img5


# --------------------------
# Parameter grids
# --------------------------
# Porosity and gas (fluid-1) saturation grids (exponentially spaced for resolution near low/high ends)
nPOR = 100
nSAT = 200
SAT_min = 0.0 + 1e-06
SAT_max = 100.0 - 1e-06
POR_min = 0.0 + 1e-06
POR_max = 60.0 - 1e-06

# Mineral mixing (two-mineral template)
f1 = 0.9
f2 = 0.1
Km1 = 38 * 1.0e09
Km2 = 21 * 1.0e09
MUm1 = 44 * 1.0e09
MUm2 = 7 * 1.0e09
RHOm1 = 2650
RHOm2 = 2580

# Rock/fluid properties
PERM = 10.0 * 1.0e-12
RHOfl1 = 0.92   # e.g., CO₂ (kg/m^3)
RHOfl2 = 1000.0 # water (kg/m^3)
Kfl1 = 0.000101 * 1.0e09
Kfl2 = 2.2 * 1.0e09
VISCfl1 = 2.2 * 1.0e-05
VISCfl2 = 0.0012
fq = 40

# Dry-frame scaling constant
c = 32

# Exponential sampling for saturation and porosity (fractions)
t = np.linspace(0, 1, nSAT)
b = 10  # exponential rate (tune as needed)
a = (SAT_max - SAT_min) / (np.exp(b) - 1)
val = (SAT_min + a * (np.exp(b * t) - 1)) / 100.0

t1 = np.linspace(0, 1, nPOR)
b1 = 5

a1 = (POR_max - POR_min) / (np.exp(b1) - 1)
val1 = (POR_min + a1 * (np.exp(b1 * t1) - 1)) / 100.0

# Output arrays
adjusted_POR = np.zeros(adjusted_data1.shape)
adjusted_SAT = np.zeros(adjusted_data2.shape)
adjusted_Vpm = np.zeros(adjusted_data1.shape)
adjusted_Qm = np.zeros(adjusted_data2.shape)
adjusted_mm = np.zeros(adjusted_data2.shape)

# Precompute model grids for speed
patVp = np.zeros((nSAT, nPOR))
patQ = np.zeros((nSAT, nPOR))

for iPOR, POR in enumerate(sorted(val1, reverse=False)):
    # Mineral/rock-frame moduli and density (two-mineral Voigt–Reuss–Hill type average)
    Kmin = 0.5 * ((f1 * Km1 + f2 * Km2) + 1 / (f1 / Km1 + f2 / Km2))
    MUmin = 0.5 * ((f1 * MUm1 + f2 * MUm2) + 1 / (f1 / MUm1 + f2 / MUm2))
    RHOmin = 0.5 * ((f1 * RHOm1 + f2 * RHOm2) + 1 / (f1 / RHOm1 + f2 / RHOm2))

    # Dry-frame scaling (contact cement style)
    Kdry = Kmin * (1 - POR) / (1 + c * POR)
    MUdry = MUmin * (1 - POR) / (1 + 3 * c * POR / 2)

    for isat, SATfl1 in enumerate(sorted(val, reverse=True)):
        SATfl2 = 1 - SATfl1
        r = 0.1 * (SATfl1 ** (1 / 3))  # patch size scales with gas saturation (heuristic)

        Bulk, Vp, Attn, RHO = PatchySatWhiteDutta(
            Kdry, MUdry, Kmin, RHOmin, POR, PERM, SATfl1, SATfl2,
            RHOfl1, RHOfl2, Kfl1, Kfl2, VISCfl1, VISCfl2, r, fq,
        )

        patVp[isat, iPOR] = Vp
        # Convert attenuation term to a 1/Q-like metric (dimensionless)
        patQ[isat, iPOR] = Attn / (np.pi * fq) * Vp

# --------------------------
# Quick diagnostic plots of the template grid (optional)
# --------------------------
plt.plot(val[::-1] * 100, patVp[:, ::10], color="black")
plt.ylabel("Vp (m/s)")
plt.xlabel("Gas saturation (%)")
plt.title("White's patchy-saturation model", fontsize=8, fontweight="bold", family="Arial")
plt.axis("tight")
plt.tight_layout()
plt.show()

plt.plot(val * 100, patQ[:, ::10], color="black")
plt.ylabel("1/Q (dimensionless)")
plt.xlabel("Gas saturation (%)")
plt.title("White's patchy-saturation model", fontsize=8, fontweight="bold", family="Arial")
plt.axis("tight")
plt.tight_layout()
plt.show()

plt.scatter(patVp[::10, ::10], patQ[::10, ::10], color="black", s=6)
plt.xlabel("Vp (m/s)")
plt.ylabel("1/Q (dimensionless)")
plt.title("White's patchy-saturation model", fontsize=8, fontweight="bold", family="Arial")
plt.axis("tight")
plt.tight_layout()
plt.show()

# --------------------------
# Grid search inversion per pixel (masked by adjusted_data4/5)
# --------------------------
for ix in range(0, 126):
    print(ix)  # DEBUG: remove or comment out in production
    for iz in range(0, 26):
        misfit0 = 1.0e15
        iisat = 0.0
        iiPOR = 0.0
        misfitVp = 0.0
        misfitQ = 0.0
        misfitm = 0.0

        if (adjusted_data3[iz, ix] > 0.01) | (adjusted_data4[iz, ix] > 0.01):
            print(ix, iz)  # DEBUG: remove or comment out in production
            for iPOR, POR in enumerate(sorted(val1, reverse=False)):
                for isat, SATfl1 in enumerate(sorted(val, reverse=True)):
                    # Normalized L2 misfit on Vp and 1/Q
                    misfit = 0.5 * (
                        ( (adjusted_data1[iz, ix] - 340) / (4200 - 340)
                          - (patVp[isat, iPOR] - 340) / (4200 - 340) )
                    ) ** 2 + 0.5 * (
                        ( (adjusted_data2[iz, ix] - 0.0001) / (0.2 - 0.0001)
                          - (patQ[isat, iPOR] - 0.0001) / (0.2 - 0.0001) )
                    ) ** 2

                    if misfit < misfit0:
                        misfit0 = misfit
                        iisat = SATfl1
                        iiPOR = POR
                        misfitVp = patVp[isat, iPOR]
                        misfitQ = patQ[isat, iPOR]

            adjusted_POR[iz, ix] = iiPOR
            adjusted_SAT[iz, ix] = iisat
            adjusted_Vpm[iz, ix] = misfitVp
            adjusted_Qm[iz, ix] = misfitQ
            adjusted_mm[iz, ix] = misfit0

# Save results (NumPy .npy)
np.save("adjusted_PORc32P10.npy", adjusted_POR)
np.save("adjusted_SATc32P10.npy", adjusted_SAT)
np.save("adjusted_Vpmc32P10.npy", adjusted_Vpm)
np.save("adjusted_Qmc32P10.npy", adjusted_Qm)
np.save("adjusted_mmc32P10.npy", adjusted_mm)

# --------------------------
# Figures
# --------------------------
plt.figure(figsize=(4.33, 4.33 / 1))
plt.rcParams["font.family"] = "Arial"
plt.rcParams["font.size"] = 8
plt.rcParams["font.weight"] = "bold"
plt.ylabel("Depth (m)")
plt.xlabel("Distance (m)")
plt.title("FWI Porosity", fontsize=8, fontweight="bold", family="Arial")

# NOTE: The tick values below assume a 0–100 m depth and 0–500 m distance mapping.
# Update these if your geometry or scaling differs.
y_values = [0, 19, 39, 59, 79, 99]
y_labels = ["0", "20", "40", "60", "80", "100"]
x_values = [0, 99, 199, 299, 399, 499]
x_labels = ["0", "100", "200", "300", "400", "500"]
plt.yticks(ticks=y_values, labels=y_labels)
plt.xticks(ticks=x_values, labels=x_labels)
plt.tick_params(axis="both", which="major")
plt.imshow(adjusted_POR, cmap="nipy_spectral", interpolation="gaussian", vmin=0, vmax=0.6)
cbar = plt.colorbar()
cbar.set_label("Porosity (fraction)", fontsize=8, fontweight="bold", family="Arial")
plt.axis("tight")
plt.tight_layout()
plt.savefig("GJR_Garner_f3_POR", dpi=600)
plt.show()

plt.figure(figsize=(4.33, 4.33 / 1))
plt.rcParams["font.family"] = "Arial"
plt.rcParams["font.size"] = 8
plt.rcParams["font.weight"] = "bold"
plt.ylabel("Depth (m)")
plt.xlabel("Distance (m)")
plt.title("FWI Gas Saturation", fontsize=8, fontweight="bold", family="Arial")
plt.yticks(ticks=y_values, labels=y_labels)
plt.xticks(ticks=x_values, labels=x_labels)
plt.tick_params(axis="both", which="major")
plt.imshow(adjusted_SAT, cmap="nipy_spectral", interpolation="gaussian", vmin=0, vmax=1.0)
cbar = plt.colorbar()
cbar.set_label("Gas Saturation (fraction)", fontsize=8, fontweight="bold", family="Arial")
plt.axis("tight")
plt.tight_layout()
plt.savefig("GJR_Garner_f3_SAT", dpi=600)
plt.show()

plt.figure(figsize=(4.33, 4.33 / 1))
plt.rcParams["font.family"] = "Arial"
plt.rcParams["font.size"] = 8
plt.rcParams["font.weight"] = "bold"
plt.ylabel("Depth (m)")
plt.xlabel("Distance (m)")
plt.title("FWI Grid Search Misfit", fontsize=8, fontweight="bold", family="Arial")
plt.yticks(ticks=y_values, labels=y_labels)
plt.xticks(ticks=x_values, labels=x_labels)
plt.tick_params(axis="both", which="major")
plt.imshow(adjusted_mm, cmap="nipy_spectral", interpolation="gaussian", vmin=0, vmax=0.001)
cbar = plt.colorbar()
cbar.set_label("Misfit", fontsize=8, fontweight="bold", family="Arial")
plt.axis("tight")
plt.tight_layout()
plt.savefig("GJR_Garner_f3_misfit", dpi=600)
plt.show()
