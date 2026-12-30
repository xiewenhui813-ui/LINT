# LINT | MATLAB

Complete a third-order tensor with a Tucker model, regularization of the core and mode unfoldings, and two smoothness penalties. Both demos call LINT, the RGB and video implementation based on LUTF2.

## Run one experiment

Open this package's root in MATLAB R2020b with Image Processing Toolbox. Use one package at a time because both provide demo_image and demo_video. Each demo sets seed 42, restores the path and random state, and displays the reference, degraded data and LINT reconstruction when called without outputs.

```matlab
demo_image
demo_video
[X,scores,G,Omega] = demo_image('b','S1.bmp');
[X,scores] = demo_video('c','news_qcif.mat');
```

The default image is `W1.jpg`. The default video is `news_qcif.mat` (40 grayscale frames, variable WW). For a short installation check, use `demo_video('b','news_qcif.mat',2)`. Omit the third argument for normal stopping. The optional output G is the masked input, and Omega is a logical array with true at observed entries. The two demos use separate parameter sets and one degradation setting each.

The files in dataset come from the authors' experiment folders. The original benchmark owners retain their rights. The included data are for reproducing the experiments. The local working copy contains Sandia Tensor Toolbox 2.5 in lib/tensor_toolbox. The public archive omits its files per section 2 of the supplied license. Both demos run without installing that toolbox. For optional toolbox use, install the MATLAB Tensor Toolbox from [the project site](https://www.tensortoolbox.org/) and keep its original notices. Credit Brett W. Bader and Tamara G. Kolda when using it.

## Laplace-like penalty

Set the first argument of either demo, or set opts.funchoice. lib/Laplace_fun.m returns the value and derivative with respect to r = abs(x), using the right derivative at zero. The scale e must be positive.

| Code | Name | Value | Derivative |
|---|---|---|---|
| b (default) | rational | r/(e+r) | e/(e+r)^2 |
| a | exponential | 1-exp(-r/e) | exp(-r/e)/e |
| c | arctangent | 2 atan(r/e)/pi | 2e/(pi (e^2+r^2)) |

## Tucker completion

The RGB example independently observes 2% of scalar entries. Images of height 321 or 481 are cropped by one row and one column as in image_demo. The video example follows structured loss case 1 of video_strumiss: select 80% of entries independently and drop ten of forty randomly chosen frames completely. About 60% of entries remain observed. The random seed is reset before creating each mask.

| Parameter | RGB | Video |
|---|---|---|
| beta, beta1 | 8.8, 8.8 | 17.5, 17.5 |
| alpha | [1 1 1]/3 | [1 1 1]/3 |
| n_s (smooth modes) | [1 2] | [1 3] |
| w (in mode order) | [30 30] | [3.5 150] |
| epsilon1, epsilon2 (core, spectrum) | 0.8, 0.6 | 0.9, 0.005 |
| rho | 0.001 | 0.001 |
| tol, maxiter | 0.005, 120 | 0.001, 200 |

For the original video surrogate use `demo_video('c')`. The requested release default is rational for both data types. The core and the matrix updates always use the same choice. The supplied scales are fixed when changing surrogates. For observed data, copy the options from the corresponding demo and call `[X,iter,U,S] = LINT(G,Omega,opts)` with lib on the path. The reference is unnecessary. The solver preserves measured entries and checks all five cost changes from iteration 30 onward.

The LINT driver retains the original mode-n unfold/refold code as local functions, the reweighted core update, solve_M, and the original zero multipliers for the three mode copies. The public code uses my_ttm for dense products when Tensor Toolbox is absent. If the local Tensor Toolbox is available, the factor updates use tensor and ttm. FeatureSIM.m retains the educational and research terms of Lin Zhang, Lei Zhang, Xuanqin Mou and David Zhang. Video FSIM uses the original 255 scale.

## Scores and reproducibility

Run `run_demo` to display the RGB comparison and one summary line. Use `[X,scores] = demo_image();` to retrieve the reconstruction and its metrics.

RGB reports RSE, PSNR and SSIM. Video also reports frame-averaged FSIM on the 0¨C255 scale. The field `scores.psnr` pools all entries of all channels or frames, including observed ones. For normalized data it equals `10*log10(1/mean((ref(:)-X(:)).^2))` dB. Video demos clip the result to [0,1] before evaluation. RGB uses raw output.

`scores.rse` is the Frobenius norm of the error divided by the reference Frobenius norm. SSIM uses valid 11 ¡Á 11 Gaussian windows with sigma 1.5, averaged over channels or frames. The iteration count is in `scores.iterations`.

## Citation

Please cite the following paper if you use this code or its results in your research.

Wenhui Xie, Lei-Hong Zhang, Chen Ling, and Hongjin He. **Enhancing Tucker Tensor Completion via Laplace-Like Nonconvex Surrogates and Structural Regularization**. *Journal of Scientific Computing*, 106, article 78 (2026). [Publisher page](https://doi.org/10.1007/s10915-026-03205-y)

```bibtex
@article{Xie2026LINT,
  author = {Wenhui Xie and Lei-Hong Zhang and Chen Ling and Hongjin He},
  title = {Enhancing {Tucker} Tensor Completion via {Laplace}-Like Nonconvex Surrogates and Structural Regularization},
  journal = {Journal of Scientific Computing},
  volume = {106},
  pages = {78},
  year = {2026},
  doi = {10.1007/s10915-026-03205-y}
}
```
