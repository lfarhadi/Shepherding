# PRC1 and Kinesin signal analysis

These MATLAB projects extract and analyze the intensity profile of PRC1 and kinesin molecules on microtubules. 
They detect microtubule edges and extract PRC1 and Kinesin signal for each frame. Then, they calculate 
PRC1 and Kinesin density on microtubules over time, or PRC1 and Kinesin endzone density at steady state.

--- 

## Files and Structure

- `Analyze_density_PRC1_Kin_overtime.m` – A function that extracts and analyzes PRC1 and Kinesin density on MT vs time.
- `Analyze_endzone_density_steadystate.m` – A function that extracts and analyzes PRC1 and Kinesin endzone demsity at steady state.
- `README.md` – This documentation file.

---

## Requirements

- MATLAB R2020a or newer
- Image Processing Toolbox
- Input image files in `.tif` format with consistent naming.

---

## Input

Place the following files in your dataset folder:

- `*_Binary_inverted.tif` — Binarized Kymograph image of microtubule channel
- `*_PRC1.tif` — Kymograph image of PRC1 channel
- `*_Kin.tif` — Kymograph image of kinesin channel

Some notes:
- Kymographs should have the same dimensions. 
- Kymographs are adjusted in a way that endzone is always on the right side of a microtubule.
- For `Analyze_density_PRC1_Kin_overtime.m` : The kymograph are typically  made of 200-400 frames (10-20 min).
- For `Analyze_endzone_density_steadystate.m` : The kymographs are typically made of 10 frames (30 sec).

---