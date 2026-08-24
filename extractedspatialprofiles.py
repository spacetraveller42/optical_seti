from comparespecandraw import plot_raw_image, find_order
import numpy as np
from astropy.io import fits
import matplotlib.pyplot as plt
from matplotlib.image import NonUniformImage
from matplotlib.patches import Rectangle

def get_raw_cutout(specfilename, rawfilename, lamb, lamb_range=None, n_wav=4096):
    specfits = fits.open(specfilename)
    rawfits  = fits.open(rawfilename)

    (ccd, starty, endy, lam_start, lam_end, lam_mid) = find_order(lamb)[0]

    im         = rawfits[ccd].data
    rows, cols = im.shape
    data       = np.flip(im.transpose(), axis=1)

    p = np.polynomial.Polynomial.fit([1, 4096/2, 4096],
                                      [lam_start*10, lam_mid*10, lam_end*10], 2)
    _, lam_nonuniform = p.linspace(n=4096)

    if lamb_range:
        wav_lo, wav_hi = lamb_range[0]*10, lamb_range[1]*10
    else:
        wav_lo, wav_hi = lam_start*10, lam_end*10

    lam_uniform  = np.linspace(wav_lo, wav_hi, n_wav)
    data_sliced  = data[starty:endy, :]

    cutout = np.zeros((data_sliced.shape[0], n_wav))
    for i, row in enumerate(data_sliced):
        cutout[i, :] = np.interp(lam_uniform, lam_nonuniform, row) - np.min(im)

    specfits.close()
    rawfits.close()

    return cutout, lam_uniform


def plot_cutout(cutout, lam_uniform, title='', countmin=-1, countmax=-1):
    if countmin == -1:
        countmin = np.mean(cutout) - 2 * np.std(cutout)
        countmax = np.mean(cutout) + 6 * np.std(cutout)

    fig, ax = plt.subplots(figsize=(12, 4))
    dispim = NonUniformImage(ax)
    dispim.set_data(lam_uniform, np.arange(cutout.shape[0]), cutout)
    dispim.set_clim(vmin=countmin, vmax=countmax)
    ax.add_image(dispim)
    ax.invert_yaxis()
    ax.set_xlim(lam_uniform[0], lam_uniform[-1])
    ax.set_ylim(0, cutout.shape[0])
    ax.set_xlabel('Wavelength (Å)')
    ax.set_ylabel('Spatial pixel')
    ax.set_title(title)
    plt.show()

def extract_subcutouts(cutout, lam_uniform, window=0.5, slit_half=4):
    slit_width = 2 * slit_half + 1

    # Find airglow peak wavelength
    summed_spec = np.sum(cutout, axis=0)
    peak_idx    = np.argmax(summed_spec)
    peak_wav    = lam_uniform[peak_idx]
    print(f"peak at {peak_wav:.2f} Å")

    # Define wavelength masks
    on_mask     = (lam_uniform >= peak_wav - window)   & (lam_uniform <= peak_wav + window)
    off_lo_mask = (lam_uniform >= peak_wav - 3*window) & (lam_uniform <= peak_wav - window)
    off_hi_mask = (lam_uniform >= peak_wav + window)   & (lam_uniform <= peak_wav + 3*window)

    # Spatial center from on-line region
    profile_on_spatial = np.sum(cutout[:, on_mask], axis=1)
    center             = np.argmax(profile_on_spatial)
    row_start          = center - slit_half
    row_end            = center + slit_half + 1
    print(f"Slit center: pixel {center}, extent: {row_start} to {row_end}")

    countmin = np.mean(cutout) - 2 * np.std(cutout)
    countmax = np.mean(cutout) + 6 * np.std(cutout)

    # --- 2D overview with boxes and center dot ---
    fig, ax = plt.subplots(figsize=(12, 4))
    dispim = NonUniformImage(ax)
    dispim.set_data(lam_uniform, np.arange(cutout.shape[0]), cutout)
    dispim.set_clim(vmin=countmin, vmax=countmax)
    ax.add_image(dispim)
    ax.invert_yaxis()
    ax.set_xlim(lam_uniform[0], lam_uniform[-1])
    ax.set_ylim(0, cutout.shape[0])

    ax.add_patch(Rectangle((peak_wav - window,   row_start), 2*window, slit_width, edgecolor='lime', facecolor='none', linewidth=1.5, linestyle='--', label='On airglow'))
    ax.add_patch(Rectangle((peak_wav - 3*window, row_start), 2*window, slit_width, edgecolor='cyan', facecolor='none', linewidth=1.5, label='Off (blue side)'))
    ax.add_patch(Rectangle((peak_wav + window,   row_start), 2*window, slit_width, edgecolor='red',  facecolor='none', linewidth=1.5, label='Off (red side)'))

    ax.plot(peak_wav, center, 'o', color='red', markersize=10, label=f'Center (pixel {center})')

    ax.set_xlabel('Wavelength (Å)')
    ax.set_ylabel('Spatial pixel')
    ax.set_title('Extraction regions')
    ax.legend(loc='upper right')
    plt.show()

    # --- Three subcutouts ---
    sub_on     = cutout[row_start:row_end, on_mask]
    sub_off_lo = cutout[row_start:row_end, off_lo_mask]
    sub_off_hi = cutout[row_start:row_end, off_hi_mask]

    lam_on     = lam_uniform[on_mask]
    lam_off_lo = lam_uniform[off_lo_mask]
    lam_off_hi = lam_uniform[off_hi_mask]

    fig, axes = plt.subplots(1, 3, figsize=(14, 4))
    for ax, sub, lam_sub, label, color in zip(
        axes,
        [sub_on, sub_off_lo, sub_off_hi],
        [lam_on, lam_off_lo, lam_off_hi],
        ['On Candidate', 'Off (Shorter Wavelength)', 'Off (Longer Wavelength)'],
        ['lime', 'cyan', 'red']
    ):
        dispim = NonUniformImage(ax)
        dispim.set_data(lam_sub, np.arange(row_start, row_end), sub)
        dispim.set_clim(vmin=countmin, vmax=countmax)
        ax.add_image(dispim)
        ax.invert_yaxis()
        ax.set_xlim(lam_sub[0], lam_sub[-1])
        ax.set_ylim(row_start, row_end)
        ax.set_xlabel('Wavelength (Å)')
        ax.set_ylabel('Spatial pixel')
        ax.set_title(label)
        for spine in ax.spines.values():
            spine.set_edgecolor(color)
            spine.set_linewidth(2)

    fig.suptitle('Subcutouts')
    plt.show()

    return sub_on, sub_off_lo, sub_off_hi, lam_on, lam_off_lo, lam_off_hi

def spatial_profile(subcutout):
    spatial_profile = np.sum(subcutout, axis=1)
    normalized_spatial_profile = (spatial_profile) / (np.sum(spatial_profile))
    plt.plot(normalized_spatial_profile)
    return spatial_profile, normalized_spatial_profile
