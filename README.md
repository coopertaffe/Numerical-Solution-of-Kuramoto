# Synchronization of Spatial Kuramoto model
Numerical PDEs Project -- Cooper Taffe
## Contents
- `PresentationNoVids.pptx` - Power Point Presentation without Phase value plot videos
- `images/` - plots of phase values, order parameter and convergence 
- `PDEsProject.m` - initial code, plots final phase values and order parameter
- `video.m` - plots phase values over time as a video
- `loopK.m` - plots order parameter over with different coupling strengths
- `convergence.m` - shows temporal convergence
- `spacialstability.m` - shows order parameter for different numbers of oscillators

## References and Ai Disclaimer
I used the spatial version of the Kuramoto model outlined in Critical synchronization dynamics of the Kuramoto model on connectome and small world graphs by Ódor, G. and Kelling, J. I used Chatgpt to figure out how they were creating the adjancency matrix, W. Chat showed me the Gaussian kernel as well as a Ricker wavelet kernel, which didn’t make it into these results. I coded parameters, equations and the RK4 method myself, but Ai was largely used to create plots and videos. Ai was also used to understand more of the neuroscience context of this model.

