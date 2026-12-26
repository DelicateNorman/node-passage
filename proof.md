# Transparent pulses at a magnetized laser node

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
*Equal contributions. A question and a partial theorem for review.*

## 1. One pulse, two passages

A slowly varying drive can carry a magnetized electron through the same band of parametric instability twice. How much of the growth survives after the second crossing? We consider the linearized transverse motion, retain the carrier phase, and vary the duration continuously.

In dimensionless laser time use
$$
 b=93/100,\quad u=2/7,\quad A(s)=(13/10)e^{-s^2},
 \quad q=A(t/T)\cos(t+\theta),\quad \gamma=\sqrt{1+(u-q)^2}.
$$
For $T>0$ and real carrier phase $\theta$, the equation is
$$
 \frac{d}{dt}(\gamma\dot x)=\frac{q^2-uq-b^2}{\gamma}x. \tag{1}
$$
This is our prescribed-envelope version of the drifting-node equation of Wang [1, (2)]. Here $b$ is the ratio of cyclotron to laser frequency and $u$ is a drift momentum in units of $mc$. The parameters are exact model choices: $u$ corresponds to about 20 keV of axial kinetic energy. Equation (1) defines the problem also in the tails. We do not include collective fields or corrections to the prescribed pulse.

Set $p=\gamma\dot x/b$, $\nu=b/\sqrt{1+u^2}$ and $w=x+ip$. Take the scattering map $S_\theta(T)$ from the limit of $e^{i\nu t}w$ at $-\infty$ to its limit at $+\infty$. Measure the gain by the Euclidean operator norm $G(T,\theta)=\|S_\theta(T)\|_2$ on the real plane. This maximizes over *all* incident phases of motion for each carrier phase.

\newpage

## 2. Question and result

Call a width transparent if $G(T,0)=1$. Let
$$
 {\cal Z}=\{T>0:G(T,0)=1\},\qquad
 D(T)=\max_{0\le\theta\le2\pi}\big(G(T,\theta)-1\big).
$$
**Open question.** Determine the sharp decay exponent
$$
 \sigma_*=\liminf_{\substack{T\to\infty\\T\in{\cal Z}}}
          \frac{-\log D(T)}{T},\qquad -\log 0=+\infty. \tag{2}
$$
Equivalently, find the supremum of rates $\sigma$ for which $D(T)=O(e^{-\sigma T})$ on these widths. No retuning with phase is allowed. A matching obstruction can use a subsequence.

**Partial theorem.** The set $\mathcal Z$ is unbounded. Each half pulse at phase zero has exponentially large operator norm for all large widths, including the transparent ones. Nevertheless
$$
 D(T)=O(e^{-T/600})\quad (T\in\mathcal Z,\ T\to\infty). \tag{3}
$$
We have no matching lower estimate for $D(T)$.

Wang [1, Section IV, Table II] integrates the frozen growth rate across both passages. That estimate motivates the question; the exact scattering map can also record cancellation. Bridge, Rand and Sah [2] discuss reducing amplification in passage through multiple resonance tongues. Here it is the same tongue twice, with worst input direction, fixed amplitude and unknown optical phase.

The proof first shows that the expanding input direction of the outgoing half turns without bound as $T$ increases. It next moves the *envelope* into complex time. Only a few carrier harmonics can escape an exponential estimate. Time reversal and area preservation then force the unwanted gain to be exponentially small at every transparent width. Sections 10–12 describe the finite inequalities used in the proof.

\newpage

## 3. Exact identities

Write $R=\mathrm{diag}(1,-1)$ and
$$
 \frac{d}{dt}\binom{x}{p}=F(q)\binom{x}{p},\qquad
 F(q)=\frac{1}{\sqrt{1+(u-q)^2}}
 \begin{pmatrix}0&b\\ (q^2-uq-b^2)/b&0\end{pmatrix}.
$$
The trace vanishes and $RF(q)R=-F(q)$. Free evolution is rotation by $-\nu t$. In the frame with this rotation removed the generator is bounded in norm by a constant times $|A(t/T)|$. Integrability gives the scattering limits, continuous dependence on $(T,\theta)$ by locally uniform tail bounds, and determinant one.

For fixed $T$ write the map as
$$
 w_{\rm out}=a(\theta)w_{\rm in}+c(\theta)\overline{w_{\rm in}}.
$$
Then
$$
 |a|^2-|c|^2=1,\qquad G=|a|+|c|,\qquad |c|\le G-1\le2|c|.
 \tag{4}
$$
The middle equality follows by aligning the two terms. Time reversal gives $S_{-\theta}=R S_\theta^{-1} R$, hence $a(-\theta)=a(\theta)$ and $c(-\theta)=-\overline{c(\theta)}$.

Let $H=H(T)$ be the map from time zero to the outgoing free coordinates at phase zero. Then $S_0=H R H^{-1}R$ and
$$
 T\in\mathcal Z\quad\Longleftrightarrow\quad (H^t H)_{12}=0 . \tag{5}
$$
Indeed $H R H^{-1}$ is a reflection along the two columns of $H$ and is orthogonal precisely when they are perpendicular. The whole pulse has unit gain in that case; its action need not be the identity. The incoming half has the same norm as $H$.

\newpage

## 4. The frozen band and a moving frame

Freeze the amplitude at $h$ and use $q=h\cos t$. Let $Y(t,h)$ be the fundamental matrix starting at the identity at zero, $M(h)=Y(2\pi,h)$ and $d(h)=\mathrm{tr}(M(h))/2$. For complex $h$ in $|\Im h|<1$ use the square root positive at real arguments, continued through the right half-plane of $1+(u-q)^2$.

Here is the first finite input, proved in Sections 10–11. For $0\le h\le1.3$ we have $d(h)<1$. The function $d+1$ has two simple zeros in
$$
 (1.011,1.012),\qquad (1.173,1.174)
$$
and is negative just between them. In slow time $s=t/T\ge0$, write $(s_1,s_2)$ for the corresponding open instability interval.

For real $h$ use
$$
 B(h)=(2\pi)^{-1}\log(-M(h)),\qquad P(t,h)=Y(t,h)e^{-t B(h)} .
$$
The principal log is smooth here. Indeed $\det M=1$ and $d<1$ exclude negative real eigenvalues of $-M$, even at the double eigenvalues $+1$ of $-M$. The log is real and traceless. $P$ is antiperiodic under $t\mapsto t+2\pi$. It and its inverse and amplitude derivative are bounded on this amplitude range.

For the phase-zero outgoing half put $(x,p)^t=P(t,A(s))z(s)$. Then
$$
 z'=(T B(A(s))+K_T(s))z,\qquad
 K_T=-P^{-1}P_h A'(s), \tag{6}
$$
where $P$ is evaluated at $(Ts,A(s))$. The perturbation is bounded by a constant times $|A'|$, independently of $T$. At $s=0$ the frame is the identity. At the far end returning to free coordinates costs only bounded factors.

\newpage

## 5. Growth of one half

On the elliptic intervals the eigenvalues of $B(A(s))$ are $\pm i\omega$ and in the gap they are $\pm\kappa$, where
$$
 \omega(s)=\frac{\arccos(-d(A(s)))}{2\pi},\qquad
 \kappa(s)=\frac{\mathrm{arcosh}(-d(A(s)))}{2\pi}
$$
on the respective intervals. We claim
$$
 \log\|H(T)\|=T J+o(T),\qquad J=\int_{s_1}^{s_2}\kappa(s)\,ds>0. \tag{7}
$$

On any closed interval avoiding the edges, pass by a smooth bounded real basis to a rotation generator or a diagonal matrix, with bounded inverse basis. Such bases follow by choosing smooth eigenvectors on an interval of simple eigenvalues; take real and imaginary parts in the elliptic case. On the final elliptic ray choose the basis as a function of amplitude down to zero. Its derivative in $s$ is then integrable. The bounded terms in the transformed equation have integrable norm on each of these fixed pieces, uniformly in $T$.

Elliptic pieces and their inverses have bounded norm by Gronwall. On a closed gap subinterval $[l,r]$ the log norm is $T\int_l^r\kappa+O(1)$. For the upper bound use the largest eigenvalue of the diagonal part. For the lower bound start on the expanding axis. The cone $|z_-|\le |z_+|$ in these diagonal coordinates is forward invariant for large $T$: on its boundary the inward rate from the two diagonal entries is at least $2T\min\kappa$ in the ratio, against a bounded perturbation. Inside the cone the expanding coordinate has log growth at least $T\kappa-O(1)$.

Delete intervals of radius $\delta$ at the edges. There, (6) gives log norms of both propagators and inverses at most $C T\delta+O(1)$ with $C$ independent of $\delta$. Compose the bounds, using inverses on the outside pieces for the lower estimate. First send $T$ to infinity and then $\delta$ to zero. This proves (7) and the same rule with the integral restricted to any fixed subinterval.

\newpage

## 6. Infinitely many transparent widths

For all large $T$, the top right singular **line** of $H$ is simple by (7) and varies continuously. Take a unit vector on it and propagate it by the inverse transpose of (6). Denote the resulting covector by $v(s)$. In outgoing free coordinates its final norm is $1/\|H\|$. By Section 5, at any fixed $m$ strictly inside the gap,
$$
 \log|v(m)|=-T\int_{s_1}^m\kappa+o(T).
$$
Indeed the original forward map to $m$, transposed, gives the lower bound from $|v(0)|=1$. The remaining forward map, transposed and applied to the final covector, gives the upper bound.

In a smooth diagonal basis for the dual system on $[m,r]$ inside the gap with $r>m$, the line at $m$ must avoid the expanding cone for large $T$. Otherwise the cone estimate of Section 5 makes its norm grow to $r$, contradicting the formula at $r$. The diagonal basis at $m$ is independent of $T$. Thus the projective angle there has a continuous bounded lift for large $T$.

Continue this lift back to zero. In fact, for either fixed $m$ or any fixed $l$ between $s_1$ and $m$, the lift stays bounded on $[l,m]$ for all sufficiently large $T$. To see this, start at $m$ outside the forward expanding cone of the dual system. Its complementary cone is backward invariant by the same ratio estimate. The smooth change of basis on this fixed interval costs a bounded angle.

On $[0,s_1-\delta]$ the dual rotation basis gives angular derivative $\pm T\omega+O_\delta(1)$, with fixed sign in the leading term and bounded change of endpoint angles. The strip $[s_1-\delta,s_1+\delta]$ costs at most $C T\delta+O(1)$ directly from (6). Therefore the lifted angle at zero divided by $T$ tends to
$$
 \pm \int_0^{s_1}\omega(s)\,ds\ne0.
$$
Here a single lift is anchored at $m$ before taking $\delta\downarrow0$. By continuity the singular line coincides with a coordinate axis for unboundedly many widths. Equation (5) gives transparency at each such coincidence.

\newpage

## 7. A bound after shifting the envelope

For $z$ complex, replace $q$ by $A((t-z)/T)\cos t$. The free-coordinate map $\widetilde S(z)$ is analytic for $|\Im z|/T\le\eta=9/40$ and in a neighborhood thereof. Indeed the envelope on this strip has modulus below 1.4 and imaginary part below 0.32. For the latter use
$$
 |\Im A(x+iy)|\le(13/10)e^{y^2}\,2|y|\max_x |x|e^{-x^2}.
$$
The Gaussian bounds give locally uniform convergence of the interaction evolution by its iterated integral series.

Use the fixed complex basis $(w,\bar w)$ for the complexification, with components independent for complex $z$. For real $z=\theta$, the substitution $t=\tau+\theta$ shows that the first row of $\widetilde S(\theta)$ is
$$
 \big(a(\theta),\ e^{2i\nu\theta}c(\theta)\big). \tag{8}
$$
Both incoming and outgoing coordinates acquire the factor $e^{i\nu\theta}$ under this time translation. Thus $a$ and $c$ have periodic analytic extensions, removing the extra exponential in (8).

Set
$$
 g(d)=\frac1{2\pi}\operatorname{arcosh}
            \frac{|d-1|+|d+1|}{2},\quad
 L=\int_{\mathbb R} g(d(A(s+i\eta)))\,ds .
$$
Since $\det M=1$, its eigenvalues are $\lambda,1/\lambda$. For $d=(\lambda+\lambda^{-1})/2$, the sum of the two distances in this expression is $|\lambda|+|\lambda|^{-1}$. Thus $g$ is the log spectral radius per unit fast time. We use
$$
 \limsup_{T\to\infty}\frac1T
 \log\sup_{0\le x\le 2\pi,\,\pm}\|\widetilde S(x\pm i\eta T)\|\le L.
 \tag{9}
$$
The two signs have the same integrated bound by conjugation.

\newpage

## 8. Proof of (9) and the Fourier tails

On $|s|=|t/T|\le R_0$, group the fast dynamics into blocks of $n$ full periods, aligned at multiples of $2\pi$. For fixed $n,R_0$, each block matrix differs from $M(A(s\mp i\eta))^n$ by $O_{n,R_0}(T^{-1})$, using its starting $s$. Indeed the amplitude variation, including the real shift $x/T$, is of this order and continuous dependence follows by variation of constants. End fragments have bounded log norm.

Every such frozen matrix has spectral radius at least one. In triangular unitary coordinates its $n$th power has norm at most $C(1+n)$ times its spectral radius to the power $n$, by summing the off-diagonal terms. $C$ can be uniform on the compact set of matrices. This bound includes repeated eigenvalues. Summing log norms and taking the Riemann limit gives the integral on the compact interval plus at most
$$
 \frac{2R_0}{2\pi n}\log\big(C(1+n)\big).
$$
On the tails use the interaction frame and integrate the Gaussian bound on the perturbation (Section 12). The two end rotations do not change norms. Let $T$, then $n$, then $R_0$ tend to infinity in this order. This proves (9).

Use Fourier series in $e^{-i\theta}$, with coefficients $a_j,c_j$. Shift the coefficient integrals to the two lines in (9), using (8). Then
$$
 \begin{aligned}
 |a_j|&\le\exp\{T(L+o(1)-|j|\eta)\},\\
 |c_j|&\le\exp\{T(L+o(1)-|j-2\nu|\eta)\}.
 \end{aligned}
$$
The errors are independent of $j$. Our second finite input, proved in Section 12, is
$$
 L < (3-2\nu)\eta-1/200 . \tag{10}
$$
Put $\epsilon=e^{-T/200}$. Since $0.89<\nu<0.90$, summing geometric tails gives
$$
 \sum_{|j|\ge2}|a_j|=O(\epsilon^2),\qquad
 \sum_{j\notin\{1,2\}}|c_j|=O(\epsilon).
 \tag{11}
$$

\newpage

## 9. Why two surviving harmonics are enough

In this section take $T\in\mathcal Z$. Evenness gives $a_{-1}=a_1$. With $v=e^{-i\theta}$ and $B_0=\max(|c_1|,|c_2|)$, we have
$$
 a=a_0+a_1(v+v^{-1})+O(\epsilon^2),\qquad
 c=c_1v+c_2v^2+O(\epsilon).
$$
Initially the displayed coefficients need not be bounded uniformly in $T$. Transparency at $\theta=0$ gives
$$
 |a_0|\le1+2|a_1|+O(\epsilon^2),\qquad |c_1+c_2|=O(\epsilon).
$$
Compare Fourier coefficients of $|a|^2-|c|^2=1$ at indices 2 and 1:
$$
 \begin{aligned}
 |a_1|^2&\le C\big((1+|a_1|)\epsilon^2+B_0\epsilon\big),\\
 |c_1 c_2|&\le 2|a_0 a_1|+
 C\big((1+|a_1|)\epsilon^2+B_0\epsilon\big).
 \end{aligned}
$$
Indeed the coefficient at 2 in the squared modulus of the leading part of $a$ is $|a_1|^2$, whereas there is no such coefficient for the leading part of $c$. All discarded products are controlled by (11). Since $B_0^2\le |c_1 c_2|+O(B_0\epsilon)$, absorption gives
$$
 |a_1|^2\le C(\epsilon^2+B_0\epsilon),\qquad
 B_0^2\le C(|a_1|+\epsilon^2).
$$
For the second inequality first substitute the bound on $|a_1|^2$ and absorb $O(B_0\epsilon)$ by Young's inequality.

Thus $B_0^4\le C(\epsilon^2+B_0\epsilon)$, so $B_0=O(\epsilon^{1/3})$, by splitting at $B_0=\epsilon$. Equations (4) and (11) imply (3). This does not require resolving a small residual by numerical propagation through the amplifying region.

\newpage

## 10. Enclosing the frozen monodromy

We give the finite certificate in detail. All enclosures in **verify.py** use Arb or Acb balls, with assertions enabled. Floating-point printouts are for orientation. The two required inputs are the band statement of Section 4 and (10).

For a fixed complex $h$ let the half-period matrix be
$$
 Y(\pi,h)=\begin{pmatrix}x&z\\w&y\end{pmatrix}.
$$
Reflection about $\pi$ and determinant one give $M=R Y(\pi,h)^{-1}R Y(\pi,h)$ and $d=2xy-1$. This uses a transpose-free algebraic identity, valid also at the complex nodes.

All sampled $h$ have $|h|<1.4$, $|\Im h|<0.32$, checked at the nodes. At complex fast times within $r=0.37$ of real time,
$$
 |q|\le1.4\cosh r,\qquad
 |\Im q|\le0.32\cosh r+1.4\sinh r<1.
$$
For $|q|\le Q$ and $|\Im q|\le D<1$ we use
$$
 \|F(q)\|\le\frac{b+Q(Q+u)/b}{\sqrt{1-D^2}}
$$
by taking the larger off-diagonal modulus and bounding the real part of $1+(u-q)^2$ below. This gives a bound of 10 on those disks.

Divide $[0,\pi]$ into 26 steps of length $h_t=\pi/26$. With step variable $\xi$ from 0 to 1, expand $h_t F$ through degree 44. For its coefficients $F_k$ compute the step propagator from $U_0=I$ by
$$
 nU_n=\sum_{k=0}^{n-1}F_k U_{n-1-k},\qquad 1\le n\le45.
$$
At radius $r$ in fast time, the propagator is bounded by $e^{10r}$ along radial segments. Add to each component of the sum at $\xi=1$ the Cauchy tail bound $e^{10r}(h_t/r)^{46}/(1-h_t/r)$ before multiplying steps.

\newpage

## 11. Interpolation and the real band

Interpolate $d(h)$ on $0\le h\le1.3$, and separately $d(A(s+i\eta))$ on each of five equal panels of $0\le s\le4$. Rescale each interval to $[-1,1]$. On its Bernstein ellipse of parameter $\rho=1.9$, the amplitude has modulus below 1.67 and imaginary part below 0.72. For the first interval use the semiaxes $(\rho\pm\rho^{-1})/2$ scaled by 0.65 and the real center 0.65. For the panels the imaginary part of $s+i\eta$ stays below $1/2$ in modulus; use the estimate in Section 7. Thus $\|F\|<7$ at real fast times and $|d|\le e^{14\pi}<10^{20}=D_0$ throughout, by analytic dependence on $h$.

Use $N=121$ zeros of the Chebyshev polynomial of degree $N$. The discrete cosine transform gives coefficients $c_k$ of the interpolant, constant term already halved. True Chebyshev coefficients have modulus at most $2D_0\rho^{-k}$ by integrating on the circle under the Joukowski map. Cosine modes of degree $k\ge N$ alias to zero or to one mode below $N$ up to sign, by evaluating at the odd half-grid. Thus for the interpolant retaining only $k<52$ the uniform error is bounded by
$$
 e=\sum_{52\le k<N}|c_k|+4D_0\sum_{k\ge N}\rho^{-k}.
$$
For the second derivative of the **true function** in the rescaled variable use
$$
 M_2=\sum_{k<N}k^4|c_k|+4D_0\sum_{k\ge N}k^4\rho^{-k}.
$$
Indeed $\|T_k''\|_\infty\le k^4$ by Markov's inequality twice. Bound the final sum geometrically using ratio $(1+1/N)^4/\rho$.

For the real amplitude use 5,200 equal steps of rescaled length $l=2/5200$. Between computed endpoints add $e+M_2 l^2/8$ to the chord error. This proves $d<1$ and the sign of $d+1$ outside the two stated edge boxes. Across each box the endpoints have opposite signs; every step slope with error $2e/l+M_2 l$ has the required strict sign.

\newpage

## 12. The complex integral

On each complex panel use 2,048 equal steps in the rescaled variable, $l=2/2048$. Write $f(z)=(|z-1|+|z+1|)/2$. This function is convex and 1-Lipschitz in the complex plane. Thus throughout a step it is bounded by
$$
 \max(f(z_j),f(z_{j+1}))+e+M_2 l^2/8,
$$
where $z_j$ are the computed endpoint values of the truncated interpolant. The chord error bound holds in the plane by the usual integral remainder, or by projecting on each unit direction. Apply the increasing real inverse hyperbolic cosine to this upper bound. Multiply by $0.4 l/\pi$ for the integral of $g$, including the reflected negative half. The two halves agree by complex conjugation and evenness of $A$.

For $|s|\ge4$ the amplitude has modulus below $10^{-5}$. When $|q|\le10^{-5}$,
$$
 \|F(q)-F(0)\|\le10|q|
$$
by differentiation: the derivative of the inverse square root has modulus at most $(u+10^{-5})/(1-10^{-10})^{3/2}$ and the numerator derivative costs at most $(u+2\cdot10^{-5})/b$. Rotation removal and Gronwall therefore give $g(d(h))\le10|h|$ there. The perturbation integral on the two tails is bounded by
$$
 20\cdot(13/10)e^{\eta^2-16}/8<10^{-6}.
$$
This also justifies sending the cutoff to infinity in (9), using the same Gaussian estimate with a bounded fast-time real translation.

The sum of the five upper enclosures before adding $10^{-6}$ is about 0.26707514. The check with the tail included yields
$$
 (3-2\nu)\eta-L>0.005 .
$$
The independent calculation in **cayley.py** uses a full period and a different integrator, giving $L\approx0.26691442$. Only the enclosure is used in the proof. A demand for 0.006 from the same certificate fails.

\newpage

## 13. What is not determined

The contour estimate is one-sided. It uses a block norm bound on a complex line, discards cancellations between blocks, and then loses more in the Fourier comparison. It does not show that *any* discarded harmonic has the size of its upper bound. For a sharp rate one needs to control cancellations at the transparent widths themselves.

For illustration **probe.py** searches for zeros in (5), integrating out to $6.3T$. At three approximate zeros the phase $\pi$ gives the following values of $|c|$ (not maxima):
$$
 \begin{array}{c|ccc}
 T&32.24037&77.51761&123.73827\\ \hline
 |c(\pi)|&0.0120&5.36\cdot10^{-5}&5.32\cdot10^{-7}
 \end{array}
$$
Use unrounded roots when integrating. The diagnostic is sensitive to both width and solver error: at $T\approx217.55$ two tolerances give results differing by orders of magnitude. No inference of sharpness, simplicity or spacing of the zeros is made from these data. In particular, small end gain is compatible with large excursions during the pulse and does not prove confinement of a finite sheet.

**Sources and scope.** The new question is (2), motivated by but distinct from the detector and collective effects in [1,3]. The abstract of [2] discusses initial conditions and relative amplitudes as controls. Related approaches include connection formulas for a slowly swept nonlinear wave [4] and resonant tunneling for adiabatic periodic operators [5].

1. C. H.-T. Wang, [Parametric stability and ponderomotive confinement of a laser-driven magnetized electron sheet](https://arxiv.org/abs/2612.09937v1) (6 December 2026), Section IV.
2. J. Bridge, R. Rand and S. M. Sah, [Slow Passage through Multiple Parametric Resonance Tongues](https://doi.org/10.1177/1077546309103263) (2009), pp. 1581–1600.
3. C. H.-T. Wang et al., [Detecting the Unruh effect with Landau levels at a magnetically stabilized laser node](https://arxiv.org/abs/2612.04303v1) (2 December 2026).
4. S. Glebov, O. Kiselev and N. Tarkhanov, [Slow passage through parametric resonance for a weakly nonlinear dispersive wave](https://arxiv.org/abs/0806.3338) (2008).
5. A. Fedotov and F. Klopp, [Weakly resonant tunneling interactions for adiabatic quasi-periodic Schrödinger operators](https://arxiv.org/abs/math-ph/0408006) (2004 preprint).
