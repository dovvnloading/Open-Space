# Observatory image plates

The [plate manifest](plates.json) records the image file, attribution, context and SHA-256 digest for each cover. The ten archive JPEGs and the r-band FITS preserve the downloaded bytes. The dossiers separately link to the observations used for their measurements.

## Research atlas

The [topic illustrations](atlas/) are original procedural renderings. Their textures, light and orbital paths are symbolic. The layout encodes subject groupings only. The eighth illustration uses the credited Mars mosaic below. Counts come from the loaded catalog.

## Mars

NASA/JPL-Caltech assembled 102 Viking Orbiter images into a perspective mosaic of the Valles Marineris hemisphere. The site displays NASA's 1,024-pixel rendition. MAVEN measured the ions and electrons in the August 2025 dossier from orbit. [NASA image and credit](https://science.nasa.gov/resource/mars-planet-globe/)

## The Sun

The image desk uses eight 1,024-pixel STEREO-A/SECCHI/COR2 browse frames from 13 July 2021, credited to STEREO/SECCHI/NRL. One frame per hour runs from 15:08:45 to 22:08:45 UTC. The 19:08:45 frame doubles as the cover. Every frame retains its archive URL, observing time and file digest in the manifest. The occulting disk blocks the central Sun. DONKI lists coronal mass ejections starting at 16:12 and 18:53 UTC and describes overlap in COR2 imagery. This frame supplies coronal context. The direction used to compare possible source regions comes from Solar Orbiter/STIX hard X-rays. [COR2 daily archive](https://stereo-ssc.nascom.nasa.gov/browse/2021/07/13/ahead/cor2/1024/) · [Deposited DONKI entries](../../results/2021-july-13-farside-eruption/inputs/donki_extract.json)

## J0826+7002

The Pan-STARRS1 Surveys and STScI/MAST supply the i, r and g stacks mapped to red, green and blue. The request takes 160 native pixels per side at approximately 0.25 arcseconds per pixel and renders a 512-pixel JPEG. The requested center (126.5341175°, +70.0456447222222°) is the mean of the two catalog positions in the deposited target table. Their great-circle separation is 5.8295 arcseconds. The [bundled r-band FITS](j0826-r-wcs.fits) places A at (76.83858, 68.47663) and B at (82.92748, 90.99469) on its zero-indexed native grid. Its center is 0.112 arcseconds from the requested midpoint. The overlay converts pixel centers to edge fractions and flips the FITS vertical coordinate for the JPEG. It places A at (0.483366142, 0.568896048) and B at (0.521421757, 0.428158197) measured from the upper-left image edge. The survey image shows the field. The timing comparison uses ZTF and Gaia light curves. [Target positions](../../results/j0826-lens-delay/targets.csv) · [Matching r-band FITS cutout with celestial coordinates](https://ps1images.stsci.edu/cgi-bin/fitscut.cgi?ra=126.5341175&dec=70.0456447222222&size=160&format=fits&red=/rings.v3.skycell/2550/058/rings.v3.skycell.2550.058.stk.r.unconv.fits) · [PS1 archive and survey acknowledgements](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812201/Pan-STARRS1%2Bdata%2Barchive%2Bhome%2Bpage) · [Pan-STARRS1 Surveys, Chambers et al.](https://arxiv.org/abs/1612.05560)

A separate check located local maxima in the 512-pixel JPEG luminance image after a two-pixel Gaussian smoothing. Within ten-pixel apertures, using the median background from radii 14–20 pixels, the centroids lay 2.77 and 2.20 display pixels from the predictions for A and B. Both agree to 0.22 arcseconds at the field’s nominal scale. These centroids check the overlay visually. Repeated FITS downloads changed the file-creation date card while preserving the remaining header and pixel bytes. [STScI cutout conventions and JPEG orientation](https://ps1images.stsci.edu/ps1image.html)

## WISE J0458+6434

Open-Space created this brown-dwarf illustration with OpenAI ImageGen. The cloud bands, colors and globe are artistic choices. The investigation follows an unresolved radio source near the binary. Its evidence figure shows the archived radio images. [Original artwork record](https://github.com/dovvnloading/Open-Space/blob/4a2f6d0936cd2e54335590bac41d1b62ae90aa53/observatory/assets/CREDITS.md) · [Radio investigation](../../results/wise-j0458-radio/README.md)

## In memory of Scott Wesney

The [printable chart](scott-wesney.svg) and [flight chart](gaia-field.svg) show the [Pan-STARRS1 Surveys](https://arxiv.org/abs/1612.05560) field from [STScI/MAST](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812201/Pan-STARRS1%2Bdata%2Barchive%2Bhome%2Bpage) with all 197 positions from the investigation’s [Gaia DR3 reference table](../../results/star-quasar-alignments/plate-reference.csv) at J2016.0. The printed field spans 12.5 arcminutes, north up and east left. The dotted rings have radii of 2, 4 and 6 arcminutes about the quasar, Gaia 2124576942438079872. The foreground star, Gaia 2124576942440058752, lies to its right.

The [photograph](scott-field.jpg) combines six multi-epoch stack cutouts in skycells 2335.049 and 2335.059. The [input manifest](scott-field.json) records the FITS URLs, exposures and SHA-256 of each decoded image array in FITS byte order. The [projection script](../data/project_field.py) normalizes by exposure time, blends the overlap, reprojects onto a common tangent plane at 0.25 arcseconds per pixel and smooths with a 0.85-pixel Gaussian. The display maps i, r and g to red, green and blue with channel balancing and an inverse hyperbolic sine stretch. Saturated stars can have masked centers. The colors are for display. This composite spans several observing dates and cannot establish the predicted separation in 2109.

Registration uses a single translation from 125 reference stars with 13 < G < 18, excluding the pair. The median distance between r-band light centroids and reference positions was 0.151 pixel across 196 measurable windows. One window lacked a usable centroid. The quasar and the star were 0.114 and 0.600 pixel from their respective reference positions. These offsets check the alignment for display. The original [analysis](../../results/star-quasar-alignments/README.md) measures motion from individual observations.

The [16-arcsecond detail](scott-pair.png) above the name and inside the poster comes from the same 64 × 64 samples, before JPEG compression. The background in the dedication is a reduced version of the mosaic. The separate deck sky in `sidereal.webp` and the arc over Mars are illustrations.

To reproduce from the repository root, install NumPy, SciPy, Astropy, Pillow and `fonttools[woff]`. Run `python observatory/data/project_field.py CACHE --fetch` to retrieve and verify the six inputs. Omit `--fetch` for an offline replay from the same cache. Then run `python observatory/data/render_field.py`. Both SVGs embed the field at its full resolution with vector type and grid lines.
