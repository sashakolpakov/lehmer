# Removing large terms from the short angular sum

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ with no root of unity among quotients of distinct conjugates. This includes [strict degree records](linear-binary-averages-at-a-degree-record.md#determinants-and-reductions-at-this-width). Write $P$ for its minimal polynomial, $H=\ln M(P)$ and $L=\ln(1/H)$. For each root $z$ of $P$ put $x_z=z/\max(1,|z|)^2$. Define

~~~math
s_j=\sum_{P(z)=0}x_z^j,\qquad
a_j=\frac{|s_j|^2}{dj},\qquad S(K)=\sum_{j=1}^K a_j.
~~~

## A bound independent of the degree

Fix $0\lt\epsilon\lt 1/3$ and take $K=\lceil d H^{1/3-\epsilon}\rceil$. For every fixed $\eta>0$, as $H\to0$,

~~~math
\boxed{\displaystyle
\sum_{\substack{1\le j\le K\\ a_j>(2+\eta)H}}a_j
   \ll_{\epsilon,\eta} \frac{S(K)}{L}.}
\tag{1}
~~~

Consequently

~~~math
\sum_{j=1}^K\min\{a_j,H\}\gg_\epsilon S(K)
                     \gg_\epsilon H^{-1/3}L .
\tag{2}
~~~

In fact, after deleting any $c_\epsilon H^{-4/3}L$ individual frequencies and all terms exceeding $3H$, the remaining sum is still at least $S(K)/2$ for some $c_\epsilon>0$ and all sufficiently small $H$. The deletion can be made after inspecting the terms.

The last inequality of (2) is the [short cutoff lower bound (6)](an-abel-sum-and-a-cutoff-below-the-degree.md#a-shorter-range-without-the-discriminant-hypothesis). The rest follows from (1) at $\eta=1$, since each further deletion costs at most $3H$. In particular an upper bound $O(H^{-1/3})$ on the left of (2) at all sufficiently small strict degree records would suffice for a positive gap. We do not have this bound.

## Choosing the width from the observed sum

Put $D=\ln d$, $S=S(K)$ and $R=\ln(S/H)$. We use $S\gg_\epsilon H^{-1/3}L$, so $R\gg L$. We have $H^{-1}\ll D^3$ by the [degree bound](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights). Also $S\ll D$ by the discriminant estimate below. There is no hypothesis relating the size of $S$ to the lower estimate from (2).

Take $n=\lceil d S/H\rceil$ and the [optimizing density](../2026-12-18/using-powers-and-rotations-together-at-the-capped-density.md#the-hypotheses-and-the-new-upper-bounds) at this width. Let $\mu$ be the sum of the Poisson probabilities at the folded roots $x_z$, using point masses at boundary roots. Thus $\widehat\mu(j)=s_j$ by conjugation symmetry. For the kernel $V(t)=-\ln|1-e^{2\pi i t}|$ on the circle of length one, there is a nonnegative bounded density $\nu$ of mass $d$ with

~~~math
V*(\mu-\nu)=h-\bar h,\qquad h\ge0,\qquad \bar h=\int h,
\qquad A=\sum_{j\ge1}\frac{|\widehat\nu(j)|^2}{j}.
~~~

Writing $E(n)$ for the log covolume of the first $n$ shifts of $P$ less $nH$, we have

~~~math
n\bar h+\tfrac12 A\le E(n)+d/2,\qquad
n\bar h\ll A/\ln(n/d).
~~~

Use the [positive Fourier cutoff (2)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#the-finite-test) at $n,k=\lceil dH^{-\epsilon/2}\rceil,K$. Completing squares in its objective gives

~~~math
E(n)+d\ll\frac{\ln(n/d)}{\ln(k/d)}
          \left(dS+d+\frac{kd}{K+1}\right)
\ll_\epsilon \frac{R}{L}dS
~~~

because $k/K\ll H^{-1/3+\epsilon/2}$. In particular

~~~math
A\ll_\epsilon dS R/L,\qquad
\bar h\ll_\epsilon H/L,\qquad
\delta:=2d(H+\bar h)=(2+o(1))dH.
\tag{3}
~~~

The choice of $n$ ensures that the potential error is small compared with $H$ even if $S$ is much larger than its known lower bound.

## Large terms in a band

We prove the estimate for the Fourier coefficients of $\nu$ first. For $\eta>0$ fixed,

~~~math
\sum_{\substack{j\ge1\\|\widehat\nu(j)|^2>(2+\eta)djH}}
             \frac{|\widehat\nu(j)|^2}{j}
      \ll_{\epsilon,\eta} dS/L .
\tag{4}
~~~

Set $Z=\lfloor e^{R/8}\rfloor$. The [joint power and rotation estimate (2)](../2026-12-18/using-powers-and-rotations-together-at-the-capped-density.md#the-hypotheses-and-the-new-upper-bounds) with both parameters $Z$ gives

~~~math
\sum_{j\le Z}|\widehat\nu(j)|^2
  \ll\frac{A+\delta Z^4}{\ln(2Z)}
  \ll_\epsilon dS/L ,
~~~

since $HZ^4\le\sqrt{HS}\le S$. This bounds all the initial terms.

For the remaining terms use the real Hilbert space pairing given by the real part of the complex inner product. Let $v_j=(\widehat\nu(jl)/\sqrt l)_{l\ge1}$. The [resultant inequality (4)](../2026-12-18/using-powers-and-rotations-together-at-the-capped-density.md#one-inequality-for-the-two-indices) gives

~~~math
\langle v_i,v_j\rangle
       \le A\,1_{i=j}+\tfrac12(i+j)\delta.
\tag{5}
~~~

We may take $\nu$ invariant under conjugation. This follows from uniqueness of the maximizing density by strict concavity on densities of fixed mass in the [variational formula](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error). In particular $\widehat\nu(j)$ is real.

Fix $\rho>1$ with $2\rho\lt 2+\eta$. In a band $Y\lt j\le\rho Y$ retain the indices of (4) of one sign of $\widehat\nu(j)$, forming a set $I$. Put $b_j=|\widehat\nu(j)|$ and $B=\sum_{j\in I} b_j^2$. Keeping the first coordinate and applying (5) with nonnegative coefficients gives

~~~math
B^2\le\left\|\sum_{j\in I}b_jv_j\right\|^2
   \le AB+\rho Y\delta\left(\sum_{j\in I} b_j\right)^2
   \le AB+\frac{\rho\delta}{(2+\eta)dH}B^2.
~~~

The last inequality uses $b_j>\sqrt{(2+\eta)dHY}$ on $I$. By (3) the last coefficient is bounded away from one, so $B\ll_\eta A$. Summing both signs and the geometric sequence $Y=Z,\rho Z,\ldots$ bounds the remaining weighted sum by $O_\eta(A/Z)=O_{\epsilon,\eta}(dS/L)$. This proves (4).

## Returning to the actual moments

All powers retain degree $d$. Thus for every $j\ge1$ the [smoothed discriminant calculation (2)](an-abel-sum-and-a-cutoff-below-the-degree.md#an-almost-constant-sum-of-positive-densities) applied to the minimal polynomial of $\alpha^j$ at smoothing parameter $\lambda=d^{-2}$ gives

~~~math
\sum_{l\ge1}e^{-2\lambda l}\frac{|s_{jl}|^2}{l}
 \le d\ln\frac1{1-e^{-2\lambda}}+2djH+d^2\lambda.
~~~

The calculation is valid at every positive $\lambda$, by the same contraction inequality. At $j=1$ this proves $S\ll D$ since $K\le d$ eventually. Keeping $l=1$ at each $j\ge D^2/H$ gives $a_j\le(2+o(1))H$ uniformly.

For $j\lt D^2/H$, the Fourier coefficient of the potential identity gives $|s_j-\widehat\nu(j)|\le2j\bar h$. Hence

~~~math
\sum_{1\le j\lt D^2/H}\frac{|s_j-\widehat\nu(j)|^2}{j}
   \ll (D^2/H)^2\bar h^2 \ll_\epsilon D^4=o(dS/L).
~~~

Whenever $a_j>(2+\eta)H$, either $|\widehat\nu(j)|^2>(2+\eta/2)djH$ or the difference has modulus at least $(1-\sqrt{(2+\eta/2)/(2+\eta)})|s_j|$. Using (4) at $\eta/2$ and the last bound therefore proves (1).

## Separated frequency scales on a longer interval

Here is an independent restriction from prime powers. Fix $0\lt a\lt b\le1$ and put

~~~math
N=\left\lceil\frac{4d}{aL}\right\rceil,\qquad
K'=\lfloor NH^{-b}\rfloor,\qquad S'=S(K').
~~~

If $\mathcal D$ is any collection of at most $c_{a,b}\sqrt L$ dyadic bands $[2^m,2^{m+1})$ with integral $m$, then

~~~math
\boxed{\displaystyle
       \sum_{\substack{1\le j\le K'\\j\notin\bigcup\mathcal D}} a_j
                 \gg_{a,b}\frac{H^b L^2}{S'}.}
\tag{6}
~~~

In particular at least $c_{a,b}^{\prime}\sqrt L$ bands with pairwise separation by a factor of at least two carry, **each**, unnormalized energy $\sum |s_j|^2/j\gg_{a,b} dH^b L^2/D^2$ through $K'$. Indeed $S'\ll D$ by the smoothed estimate at $j=1$ since $K'=o(d^2)$, and there are $O(D)$ bands meeting $[1,K']$. Remove the bands of largest energy and apply (6) to bound the energy of the next band from below by the remaining total divided by $O(D)$. Taking alternating bands in order of frequency gives the stated separation. The resulting per-band lower bound is $d^{1-o(1)}$, but need not give a fixed fraction of the total. The longer interval here extends above degree $d$.

For the proof, the interval $[H^{-a},H^{-b}]$ contains $\gg_{a,b} L$ full dyadic bands. The ratios between two specified bands in $\mathcal D$ meet at most three dyadic bands. Taking $c_{a,b}$ small leaves a full dyadic band containing no such ratio. By Bertrand's postulate choose a prime $p$ in that band. Hence for every positive integer $j$ at least one of $j,pj$ lies outside $\bigcup\mathcal D$.

For the polynomial of $\alpha^p$ the log measure is $pH$ and the resultant with $P$ has absolute value at least $p^d$ by Frobenius. The [finite Fourier minorant (2)](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-quadratic-form-at-one-cutoff) supplies weights $0\le w_j\le1$ with

~~~math
\sum_{1\le j\lt N} w_j\frac{s_j s_{pj}}{dj}
 \le (1+p)H-\ln p+\frac{d\ln2}{N}\le -aL/2
~~~

for all sufficiently small $H$. Both indices lie in $[1,K']$. Write $T$ for the sum on the left of (6). Split the pairing according as $j$ lies outside or inside $\bigcup\mathcal D$. By Cauchy–Schwarz its absolute value is at most $2\sqrt{pTS'}$, proving (6).
