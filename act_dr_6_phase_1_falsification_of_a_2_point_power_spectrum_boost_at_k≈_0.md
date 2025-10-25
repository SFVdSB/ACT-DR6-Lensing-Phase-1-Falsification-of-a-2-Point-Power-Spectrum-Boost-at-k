% Overleaf-ready LaTeX article
\documentclass[11pt]{article}
\usepackage[a4paper,margin=1in]{geometry}
\usepackage{amsmath,amssymb}
\usepackage{siunitx}
\usepackage{graphicx}
\usepackage{booktabs}
\usepackage{hyperref}
\usepackage{enumitem}
\setlist{noitemsep}
\hypersetup{colorlinks=true,linkcolor=blue,citecolor=blue,urlcolor=blue}
\title{ACT DR6 Lensing (Phase 1): Falsification of a \emph{2--Point} Power--Spectrum Boost at $k\!\simeq\!0.10\,h\,\mathrm{Mpc}^{-1}$}
\author{Steven Hoffmann}
\date{October 25, 2025}

\begin{document}
\maketitle

\begin{abstract}
We test a previously proposed multiplicative enhancement to the linear matter power spectrum---a Gaussian-in-$\ln k$ ``2--point'' template with amplitude $A_{\rm eff}$ and width $\sigma_k$, placed at a bounce-derived cutoff scale $k_{\rm cut}$---against the ACT DR6 CMB lensing bandpowers. Holding $k_{\rm cut}$ fixed to the value inherited from the wall geometry ($k_{\rm cut}\!=\!0.10142\,h\,\mathrm{Mpc}^{-1}$), profiling over $\sigma_k$ and a global calibration $\mathrm{cal}$, we find the data are fully consistent with $A_{\rm eff}\!=\!0$ and decisively exclude the originally predicted amplitude $A_{\rm eff}\!\simeq\!2.75$. A profile-likelihood comparison gives $\Delta\chi^2(A_{\rm eff}{=}2.75\,\text{vs}\,0)\approx 4.88\times 10^2$, i.e. $>\!22\sigma$ tension for one constrained degree of freedom. We therefore conclude that the specific \emph{2--point} boost, at the bounce-anchored $k_{\rm cut}$ and with the bounce-anchored amplitude, is falsified by ACT DR6 lensing. This test does not address higher-point signatures (e.g., trispectrum) or alternate shapes/placements.
\end{abstract}

\section{Introduction}
A previous first-principles pipeline mapped parameters of a two-field thick-wall O(4) bounce (SFV/dSB) to a large-scale enhancement of the linear matter power, posited to alleviate the abundance of bright JWST galaxies at $z\!\gtrsim\!10$ without invoking old stellar populations. In that construction, both the amplitude and the placement of the enhancement were anchored to bounce observables via
\begin{equation}
A_{\rm eff} = \left(\frac{v_\phi}{v}\right)^4\!\left(\frac{w}{R}\right)^2,\qquad k_{\rm cut} = \frac{\gamma_k}{R},
\end{equation}
with $(v_\phi, v)$ vacuum expectation values and $R/w$ the wall geometry. Using $(v_\phi, v)\!=\!(9.9,4.2)\times 10^{-5}M_\mathrm{pl}$ and $R/w\!\simeq\!3.35$ implied $A_{\rm eff}\!\approx\!2.75$. Here we confront that \emph{specific} 2--point template with ACT DR6 CMB lensing.

\section{Data and Template}
\paragraph{Dataset.} ACT DR6 lensing bandpowers, covariance, and binning matrix (likelihood v1.2). We use the ACT-provided bandpowers $C_b^{\kappa\kappa}$ and their covariance as distributed with the public likelihood.

\paragraph{Template.} We test a multiplicative enhancement to the fiducial lensing baseline of the form
\begin{equation}
T(k;A_{\rm eff},\sigma_k) = 1 + A_{\rm eff}\,\exp\Big[-\tfrac{1}{2}\Big(\tfrac{\ln(k/k_{\rm cut})}{\sigma_k}\Big)^2\Big],
\label{eq:template}
\end{equation}
with $k=(L+0.5)/\chi_{\rm pivot}$, $\chi_{\rm pivot}=3000\,h^{-1}\,\mathrm{Mpc}$, and $k_{\rm cut}$ fixed to the bounce-inherited value $0.1014216416\,h\,\mathrm{Mpc}^{-1}$. The ACT lensing baseline is constructed by a smooth data-driven filter of the bandpowers (Savitzky--Golay/boxcar hybrid), and we include a global calibration parameter $\mathrm{cal}$ (multiplying the baseline$\times T$) with a broad prior.

\section{Method}
We perform a dense grid search over $(A_{\rm eff},\sigma_k,\mathrm{cal})$ with priors: $A_{\rm eff}\sim\mathcal{N}(\mu{=}2.75,\sigma{=}1.375)$ (used only for reporting; exclusion statements rely on profile likelihoods), $\ln\sigma_k\sim\mathcal{N}(\mu{=}{-}1.772,\sigma{=}0.5)$, and $\mathrm{cal}\sim\mathcal{N}(1,0.2)$. We also scan a log-uniform calibration grid $\mathrm{cal}\in[10^{-12},10^{12}]$ to ensure robustness. For each $(A_{\rm eff},\sigma_k,\mathrm{cal})$, we compute
\begin{equation}
\chi^2 = (\mathbf{d}-\mathbf{m})^T\,\mathbf{C}^{-1}(\mathbf{d}-\mathbf{m}), \quad \mathbf{m}=\mathrm{cal}\,\mathbf{B}\circ\mathbf{T},
\end{equation}
where $\mathbf{d}$ are ACT bandpowers, $\mathbf{C}$ is the covariance, $\mathbf{B}$ is the baseline vector, and $\mathbf{T}$ is the binned version of Eq.~\eqref{eq:template}. We report both the global best fit and the profile-likelihood $\chi^2(A_{\rm eff})$ after optimizing $(\sigma_k,\mathrm{cal})$ at fixed $A_{\rm eff}$.

\section{Results}
\subsection{Global best fit and profile over $A_{\rm eff}$}
The global best fit under the 3-parameter scan is
\begin{equation}
A_{\rm eff}^{\rm best}=0.025,\qquad \sigma_k^{\rm best}=0.1625,\qquad \mathrm{cal}^{\rm best}=1.0,\qquad \chi^2_{\rm best}=17.037.
\end{equation}
The null-amplitude case ($A_{\rm eff}=0$) yields $\chi^2(A{=}0)=17.143$, so $\Delta\chi^2=+0.107$ in favor of a tiny positive amplitude---\emph{statistically negligible}. In contrast, the bounce-anchored amplitude $A_{\rm eff}=2.75$ (with $\sigma_k$ and $\mathrm{cal}$ profiled) gives $\chi^2=505.64$, i.e.
\begin{equation}
\Delta\chi^2(A{=}2.75\,\text{vs}\,A{=}0)\approx 488.49,\quad \Rightarrow\ \text{exclusion at }\sqrt{\Delta\chi^2}\gtrsim 22\,\sigma\ \text{(1 d.o.f.)}.
\end{equation}
\noindent A representative profile over $A_{\rm eff}$ at several fixed values is summarized in Table~\ref{tab:profileA}. The data prefer $A_{\rm eff}{\approx}0$, and any $\mathcal{O}(1)$ boost is decisively ruled out.

\begin{table}[h]
\centering
\sisetup{table-format=1.2}
\caption{Profile-likelihood summary at selected $A_{\rm eff}$ values (profiling over $\sigma_k$ and $\mathrm{cal}$).}
\label{tab:profileA}
\begin{tabular}{@{}rrrr@{}}
\toprule
$A_{\rm eff}$ & $\chi^2_{\rm eff}$ & $\sigma_k^{\rm prof}$ & $\mathrm{cal}^{\rm prof}$ \\
\midrule
0.00 & 17.143 & 0.1700 & 1.0000 \\
0.25 & 24.042 & 0.1100 & 1.0000 \\
0.50 & 49.786 & 0.1000 & 1.0000 \\
0.75 & 95.187 & 0.0975 & 1.0000 \\
1.00 & 133.287 & 0.1500 & 0.7943 \\
2.75 & 505.637 & 0.3500 & 0.3981 \\
\bottomrule
\end{tabular}
\end{table}

\subsection{Model vs. data (diagnostic)}
For the best-fit parameters, the model baseline$\times T$ closely tracks the ACT bandpowers; Table~\ref{tab:Ltable} lists the binned multipole centers $L_b$, the model $C_b^{\kappa\kappa}$, and the data $C_b^{\kappa\kappa}$ values (units: the ACT DR6 native bandpower units).

\begin{table}[h]
\centering
\caption{Representative $L_b$ with model vs data values for the best-fit template.}
\label{tab:Ltable}
\begin{tabular}{@{}rcc@{}}
\toprule
$L_b$ & $C_b^{\rm model}$ & $C_b^{\rm data}$ \\
\midrule
15 & $2.342\times10^{-7}$ & $2.430\times10^{-7}$ \\
30 & $2.389\times10^{-7}$ & $2.304\times10^{-7}$ \\
53 & $2.175\times10^{-7}$ & $2.354\times10^{-7}$ \\
83 & $1.802\times10^{-7}$ & $1.822\times10^{-7}$ \\
123 & $1.400\times10^{-7}$ & $1.368\times10^{-7}$ \\
172 & $1.003\times10^{-7}$ & $1.000\times10^{-7}$ \\
232 & $7.562\times10^{-8}$ & $7.578\times10^{-8}$ \\
302 & $6.993\times10^{-8}$ & $6.167\times10^{-8}$ \\
383 & $4.782\times10^{-8}$ & $4.391\times10^{-8}$ \\
476 & $3.497\times10^{-8}$ & $4.091\times10^{-8}$ \\
582 & $2.513\times10^{-8}$ & $2.493\times10^{-8}$ \\
701 & $1.911\times10^{-8}$ & $1.558\times10^{-8}$ \\
833 & $1.350\times10^{-8}$ & $1.516\times10^{-8}$ \\
1001 & $1.225\times10^{-8}$ & $1.438\times10^{-8}$ \\
1200 & $1.002\times10^{-8}$ & $9.059\times10^{-9}$ \\
1400 & $6.520\times10^{-9}$ & $8.340\times10^{-9}$ \\
1600 & $3.944\times10^{-9}$ & $2.738\times10^{-9}$ \\
1874 & $3.385\times10^{-9}$ & $3.818\times10^{-9}$ \\
\bottomrule
\end{tabular}
\end{table}

\section{Robustness}
\begin{itemize}
  \item \textbf{Calibration freedom:} Scanning $\mathrm{cal}$ across 24 decades leaves the preference for $A_{\rm eff}\!\approx\!0$ unchanged; large $A_{\rm eff}$ values force implausible $\mathrm{cal}$ and still yield extreme $\chi^2$ penalties.
  \item \textbf{Width $\sigma_k$:} The profile favors $\sigma_k\!\simeq\!0.16$ near $A\!\approx\!0$ but cannot rescue $A\!\gtrsim\!\mathcal{O}(1)$.
  \item \textbf{Placement:} This Phase~1 test \emph{fixes} $k_{\rm cut}$ to the bounce-anchored value; alternate placements are beyond scope here.
\end{itemize}

\section{Discussion}
This result specifically falsifies the \emph{multiplicative 2--point} enhancement at the bounce-anchored $k_{\rm cut}$ with amplitude fixed by $A_{\rm eff}=(v_\phi/v)^4(w/R)^2\simeq2.75$. Two caveats: (i) higher-point imprints (e.g., a lensing trispectrum/connected 4-point or a scale-dependent bias) are not tested here; (ii) different $k$-space shapes, or a different $k_{\rm cut}$, could be assessed in follow-up phases. As such, the present falsification targets the originally advertised 2--point power-spectrum boost and does not, by itself, adjudicate broader aspects of the SFV/dSB framework.

\section{Reproducibility}
All code and configuration used in this Phase~1 test are provided alongside this manuscript. To reproduce the main numbers and tables:
\begin{verbatim}
python act_phase1_driver_v5_2.py \
  --act_bundle ACT_dr6_likelihood_v1.2.tgz \
  --config act_dr6_phase1_config.json \
  --out phase1_out \
  --band_file phase1_out/ACT_DR6_extracted/v1.2/clkk_bandpowers_act.txt \
  --cov_file  phase1_out/ACT_DR6_extracted/v1.2/covmat_act_cmbmarg.txt \
  --binning_matrix phase1_out/ACT_DR6_extracted/v1.2/binning_matrix_act.txt \
  --baseline smooth \
  --cal_log10_min -12 --cal_log10_max 12 --cal_log10_n 241
\end{verbatim}
Key outputs written by the driver: (i) \texttt{phase1\_bestfit\_v5\_2.json} (best-fit and profile summary), (ii) \texttt{profile\_A.txt} (tabulated profile over $A_{\rm eff}$), and (iii) \texttt{phase1\_L\_Cb\_model\_data.txt} (diagnostic table for Table~\ref{tab:Ltable}).

\section{Conclusion}
ACT DR6 lensing data decisively rule out a bounce-anchored, multiplicative 2--point power-spectrum boost with $A_{\rm eff}\!\simeq\!2.75$ at $k_{\rm cut}\!\simeq\!0.10\,h\,\mathrm{Mpc}^{-1}$. Within this template family and placement, the data prefer $A_{\rm eff}{\approx}0$.

\paragraph{Data and code availability.} All configuration, driver code, and run outputs needed to reproduce the results are included with this manuscript. The ACT DR6 likelihood package is publicly available from the ACT collaboration.

\section*{Acknowledgments}
We thank the ACT collaboration for public data releases. Any errors are our own.

\end{document}

