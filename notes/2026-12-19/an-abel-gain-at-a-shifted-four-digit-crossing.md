# An Abel gain at a shifted four-digit crossing

At the scalar first crossing the [strict lower bound](a-strict-lower-bound-at-the-four-digit-crossing.md#the-bound) gives a positive constant for $N^2 A_N/S$. Allowing a shift of the multiplier makes the maximum of this normalized quantity tend to infinity. The shift is chosen before forming the Abel average and its endpoint is twice its own first crossing.

The combinatorial ingredient is a lower bound on an ordinary sum of two shifted binary words. On a chain of bases the two words can absorb a common unit cell. The costs of changing the basis telescope along the chain. This keeps the contributions from roots close to a moving circle, including when only a small proportion of the roots are close.

## A finite assertion

Assume uniform growth fails and use the [selected near-minima at the original primes](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion). At an $n$-bit prime, $n=2^j$, let $B$ be the binary subset sums of $1,y,\ldots,y^{n-1}$. Write

~~~math
      S=\ln|B|,\quad Q=2S-\ln|B+y^n\cdot B|,\quad
               \rho=S/n,\quad T=\ln(1/\rho).
~~~

The dot denotes scalar multiplication. For a nonzero multiplier $u$ form

~~~math
 \begin{aligned}
 f_u(i)&=\ln|B+u^i\cdot B|-S,\qquad
 m_u=\min\{1\le i\le n:f_u(i)\ge S/2\},\qquad N_u=2m_u,

 \\ A(u)&=\frac1{N_u}\sum_{i=1}^{N_u-1}
         (1-1/N_u)^{i-1}\left(f_u(i)-\frac i{N_u}f_u(N_u)\right).
 \end{aligned}
~~~

Omit a multiplier if the crossing does not exist. Put $m=m_2$ and, for $X\ge1$, let $\mathcal U_X$ consist of

~~~math
       u=c y^\ell,\qquad c\in\{1,2\},\qquad
       1\le|\ell|\le 100 X n/m,\qquad
                         m/(100X)\le N_u\le100m .
~~~

**Theorem 1.** On the selected sequence, $m$ exists and the following two estimates hold,

~~~math
 \boxed{\begin{aligned}
       \max_{u\in\mathcal U_{\sqrt{\ln T}}}
                          \frac{N_u^2 A(u)}S &\gg\sqrt{\ln T},
       \\ \max_{u\in\mathcal U_{\ln T}}
                          \frac{m^2 A(u)}S &\gg\ln T .
 \end{aligned}}                                                       \tag{1}
~~~

Thus the first estimate beats the scale $S/N_u^2$ even after recalibration at each tested multiplier. All quantities in (1) use ordinary counts at the original prime. For example, a uniform $o(\sqrt{\ln T})$ upper bound on the first maximum in the [finite near-minimum range](an-ordinary-rank-test-on-the-residue-classes-of-a-word.md#what-would-prove-uniform-growth) would suffice for uniform growth. Such an upper bound is open.

## A discrete lower bound with a matrix shift

Let $M$ be a unimodular integral matrix diagonalizable over $\mathbb C$, of dimension $d$, and suppose $v,Mv,\ldots,M^{d-1}v$ is an integral basis. Write $z$ for its eigenvalues counted with multiplicity. Form $B$ from all binary sums of the first $n$ columns $v_i=M^iv$ starting at $i=0$, now in $\mathbb Z^d$. Put

~~~math
   S=\ln|B|,\qquad Z=\sum_{i=0}^{n-1}[0,1]v_i,\qquad
               E_0=d+(\ln\mathop{\mathrm{vol}} Z-S)_+ .
~~~

**Theorem 2.** For any integers $a\ge1$ and $h\ge1$ with $h+d\le 3n/4$,

~~~math
 \boxed{\displaystyle
 \ln|B+a M^h B|-S\ge \sum_z\ln(1+a|z|^h)
             -O\left(a(1+d S/n)+\frac hn E_0\right).}                \tag{2}
~~~

Here $a M^h B$ is the image under the indicated linear map. The same inequality holds with $M^{-h}$ and $|z|^{-h}$ by reversing the columns. The implied constant is absolute.

### A volume inequality with different inputs

Choose real coordinates by a determinant-one-in-absolute-value change of basis in which $a M^h$ is block diagonal with blocks $\lambda_i R_i$ of dimensions $d_i$ equal to one or two, with $R_i$ orthogonal and $\lambda_i>0$. Order the blocks by decreasing $\lambda_i$ and put $p_i=\lambda_i/(1+\lambda_i)$. For an absolutely continuous random vector $X$ write $h_i(X)$ for the conditional differential entropy in block $i$ given all preceding blocks. Thus $\sum_i h_i(X)$ is its differential entropy. If $X$ is uniform on a bounded set $K$ of positive volume, this sum is $`\ln\mathop{\mathrm{vol}}K`$. Put $\Psi(X)=\sum_i p_i h_i(X)$.

For $X,Y$ uniform on finite unions $K,L$ of bounded full-dimensional parallelepipeds,

~~~math
 \ln\mathop{\mathrm{vol}}(K+a M^h L)
   \ge \sum_i d_i\ln(1+\lambda_i)
                    +\sum_i(1-p_i)h_i(X)+\Psi(Y).                    \tag{3}
~~~

Here is a proof. Rotate the blocks of $Y$ by $R_i$, preserving the block conditional entropies. First consider finite unions of axis-parallel boxes for the two sets after this rotation. Generate points in the two sets from the same independent uniform parameters, one per real coordinate, using conditional quantiles in coordinate order. At each step given the previous parameters the two scalar quantiles are increasing piecewise affine with positive slopes $u,w$ almost everywhere, with possible jumps. The output coordinate is their sum with weights $1,\lambda_i$, hence has slope $u+\lambda_i w$. The preceding output coordinates recover the preceding parameters almost surely by successive inversion. Thus its conditional differential entropy is the integral of $\ln(u+\lambda_i w)$ over the parameters, by the one-dimensional change of variables on the affine pieces. The same calculation for the inputs integrates $\ln u,\ln w$. Use

~~~math
   \ln(u+\lambda_i w)\ge
             \ln(1+\lambda_i)+(1-p_i)\ln u+p_i\ln w .
~~~

Sum and use that the entropy of the output is bounded above by the log volume of its support. For general parallelepipeds approximate the input sets from the inside by increasing unions of dyadic boxes. All prefix marginal densities of the uniform laws converge almost everywhere by integration, and are uniformly bounded on a fixed bounded box once the approximating volumes stay bounded away from zero. Thus their entropies converge by dominated convergence. The approximating sums are contained in the original sum, giving (3).

We also need a comparison between different laws uniform on subsets of the same convex body $Z$. If $X,Y$ are such laws then

~~~math
        \Psi(Y)-\Psi(X)
              \ge \ln\mathop{\mathrm{vol}}(\mathrm{supp}\,Y)
                     -\ln\mathop{\mathrm{vol}}Z-d\ln 2 .                 \tag{4}
~~~

Here we use only sets with boundary of measure zero. For each prefix projection let $V$ be the volume of its image of $Z$ and $W$ the supremal volume of a fiber in complementary coordinates. Then $`VW\le 2^d\mathop{\mathrm{vol}}Z`$. Indeed mix a fiber near the supremum halfway with a point above every projected point, then integrate over the projected copy at half scale. The prefix entropy of $X$ is at most $\ln V$ and that of $Y$ at least its full entropy minus $\ln W$. Now $\Psi$ is a weighted sum of prefix entropies with weights $p_i-p_{i+1}\ge0$, taking the last following weight to be zero. Their sum is at most one. This proves (4).

### Deleting a basis and keeping all its residues

For $0\le t\le n-d$, let $A_t$ be the set obtained on omitting the basis $v_t,\ldots,v_{t+d-1}$. In that basis write $U_t$ for the binary cube and $I_t$ for the half-open cell with coordinates in $[0,1)$. Thus $A_t+U_t=B$. Set

~~~math
                   e_t=S-\ln|A_t|+\ln 2 .
~~~

We have $\sum_t e_t\le dS+n\ln2$. Indeed choose the lexicographically first word for a uniformly chosen element of $B$. For any retained sites their bits are determined by their partial sum, by the same lexicographic rule. The entropy loss from omitting a block is at most the sum over its sites of their original conditional entropies given the preceding bits, by the chain rule. Each bit is omitted at most $d$ times.

By the [large-subset expansion argument](a-strict-lower-bound-at-the-four-digit-crossing.md#expansion-in-one-basis-controls-every-residue-class), choose $Y_t\subseteq A_t$ with $\ln|Y_t|\ge S-e_t$ such that

~~~math
      |Y_t+\{0,\ldots,a-1\}^d_t|\le \exp((a-1)e_t)|Y_t|,
~~~

where the digits are in basis $t$. In fact remove successive subsets minimizing expansion by $U_t$ until at least half of $A_t$ has been removed. Each ratio is at most $2|B|/|A_t|$. On each minimizing subset repeated addition grows by at most this factor per step by the cited argument. Take the union of the removed subsets.

Write $W_t$ for a uniform point of $Y_t+I_t$. To define a second law, sample a uniform $y_0\in Y_t$ and an independent uniform $v_0\in I_t$. Put $`W'_t=y_0+a v_0`$ and $r=y_0\bmod a\mathbb Z^d$. Given $r$, the law of $`W'_t`$ is uniform on $Y_t^{(r)}+a I_t$, using the points of that residue. Denote this conditional law by $`W'_{t,r}`$. We claim

~~~math
 \begin{aligned}
        d\ln a-\mathsf H(r)&\le (a-1)e_t,
        \\ \mathbb E_r\sum_i(1-p_i)h_i(W'_{t,r})
               &\ge\sum_i(1-p_i)h_i(W_t)-(a-1)e_t ,
 \end{aligned}                                                       \tag{5}
~~~

where $\mathsf H$ is discrete entropy. In fact the support log volume of $`W'_t`$ is at most $\ln|Y_t|+(a-1)e_t$ by the expansion estimate. Its conditional differential entropy given $r$ is $\ln|Y_t|+d\ln a-\mathsf H(r)$ by disjoint cells. This proves the first line and bounds the mutual information of $`W'_t`$ and $r$ by $(a-1)e_t$. Also $`W'_t`$ has the law of $W_t$ plus independent uniform digits from $0$ through $a-1$ in the chosen basis. Consequently $`h_i(W'_t)\ge h_i(W_t)`$ by conditioning on those digits. Conditioning instead on $r$ loses nonnegative amounts in each block whose sum is precisely the mutual information just bounded. This proves the second line.

### Summing along the chains

Put $F=\ln|B+a M^h B|$. For $h\le t\le n-d$ and fixed $r$,

~~~math
      Y_t^{(r)}+a I_t+aM^h(Y_{t-h}+I_{t-h})
                      \subseteq (Y_t^{(r)}+a M^h B)+a I_t .
~~~

Indeed $M^h I_{t-h}=I_t$ and the sum of two copies of $I_t$ is $U_t+I_t$. The shifted input has exactly that deleted basis available. The translates on the right have volume $a^d$ each. The discrete outputs for different $r$ are disjoint. Apply (3) on each residue and use $\ln\sum_r e^{x_r}\ge\mathsf H(r)+\mathbb E_r x_r$ with the law in (5). We obtain

~~~math
 \begin{aligned}
 F&\ge \mathsf H(r)-d\ln a+\sum_z\ln(1+a|z|^h)
             +\mathbb E_r\sum_i(1-p_i)h_i(W'_{t,r})+\Psi(W_{t-h})
  \\ &\ge S+\sum_z\ln(1+a|z|^h)
           +\Psi(W_{t-h})-\Psi(W_t)-(2a-1)e_t .
 \end{aligned}
~~~

Average over $t$. In the sum of potential differences the surviving positive terms have indices $0,\ldots,h-1$ and the negative ones $n-d-h+1,\ldots,n-d$. This identity holds also if the index ranges overlap. Every $W_t$ is supported in $Z$. Apply (4) to the paired terms, bounding their total below by $-O(h E_0)-\sum_{t<h} e_t$. Using the sum bound on the $e_t$ and $n-d-h+1\ge n/4$ proves (2).

## Calibration of the shifted crossings

Use the [unit lift and mixed count (1)–(2)](reading-the-contracting-radii-with-four-digits.md#the-mixed-count) at the selected prime. Write $d$ for the degree of $\beta$, $H=\ln M(\beta)$ and $z$ for its conjugates. In particular

~~~math
  H\sim\rho,\quad nH\sim S,\quad
  \frac{S}{j(\ln j)^2}\ll Q\ll \frac Sj,\quad
  \frac{Q}{\ln n}\ll d\ll \frac{Q\rho^{1/3}}T,\quad
  \rho\gg(\ln j/j)^3,\quad T\ll\ln j .
~~~

Hence $d\rho\to\infty$ and $d\ln n=o(S)$. The [scalar first crossing](counting-solutions-by-the-successive-minima-of-the-integer-equations.md#the-abel-mean-and-a-sharp-cutoff-using-only-four-digits) satisfies $2md\ln 2\sim S$.

The same comparisons apply at $y^{-1}$ with $\beta^{-1}$, replacing every conjugate by its reciprocal. Indeed the reversed binary word gives a fixed unit times the original set at each width. This preserves the two-block loss, the log measure and the degree. Reversal of the coefficient vectors preserves every shift volume of the minimal polynomial up to its unit sign. The norm test, the single-window binary volume comparison and the radial estimate for the moving cutoff therefore hold with the reversed data as well.

Take either sign $\sigma=\pm1$, a real $1/32\le x\le 2\ln T$ and $`c\in\{1,2\}`$. Choose $l$ the nearest integer to $xd/H$, and use

~~~math
       u=c y^{\sigma l},\qquad
       \lambda_z=\ln c+\sigma l\ln|z|,\qquad
       L=\sum_z(\lambda_z)_+ .
~~~

The unit norm implies $lH\le L\le lH+d\ln c$, so $L\asymp xd$. Write $N=N_u$. Uniformly for these choices,

~~~math
       N=\frac S L\big(1+O((\ln j)/j)\big),\qquad
       f_u(N)/N\le L+O(L(\ln j)/j).                                 \tag{6}
~~~

In fact the mixed count applied at $a=c^i$, $b=1$, $k=il$ gives, for every $1\le i\le 3S/(4L)$,

~~~math
                      f_u(i)=iL+O(S(\ln j)/j).
~~~

The shift fits since $il\le 3S/(4H)<n$ eventually. Also $d i\ln c\le 3S/4=o(n)$ and $d\ln c/l\ll\rho=o(\sqrt\rho)$. The log factor in the error of that theorem is $O(\ln j)$ by the lower bound on $Q$. The stated interval contains a crossing since $L/S\ll(\ln T)/j$. Applying the comparison just before and at the crossing gives the first estimate of (6). The second follows simply from $f_u(N)\le S$. In particular for $x\le 2X$ with $1\le X\le\ln T$, the tested $u$ belong to $\mathcal U_X$ for all sufficiently large indices. Indeed $l\sim xn/(2m\ln 2)$ and $N/m\sim 2d\ln2/L$ uniformly.

## Retaining the initial margins

Let $J=\lfloor T\rfloor$. For $1\le i\le J$ define

~~~math
  g(i)=f_u(i)-i f_u(N)/N,\qquad
  B_i=\sum_z\ln(1+\exp(-i|\lambda_z|)).
~~~

We claim that uniformly in the preceding choices,

~~~math
                  g(i)\ge B_i-e_i',\qquad
                    e_i'\ge0,\qquad \sum_{i=1}^J e_i'=o(d).           \tag{7}
~~~

Use (2) for the power basis of $\beta$ or $\beta^{-1}$ with $a=c^i$, $h=il$. Here $il/n\ll i x d/S=o(1)$ uniformly. Equality of the corresponding sums lifts because the log of any nonzero norm of a difference is at most $d\ln(4an)+2nH=o(n)$. By the [binary volume comparison (3)](a-power-saving-for-ordinary-binary-words-on-rotated-polynomials.md#binary-support-and-the-volume-of-the-projection), $E_0\ll Q$ for the full word. The eigenvalue sum in (2) is exactly $iL+B_i$. Thus (6) gives errors in (7) bounded by a constant times

~~~math
       2^i(1+d\rho)+\frac{i l Q}{n}+\frac{iL\ln j}{j}.
~~~

After summing and dividing by $d$, this is $O(2^J\rho+J^2(\ln T)(\ln j)/j)=o(1)$, using $d\rho\to\infty$ and $\ln 2<1$.

The function $f_u$ is subadditive by the [Ruzsa triangle inequality](one-abel-average-controls-every-smaller-dilate-of-a-binary-sumset.md#the-triangle-inequality-and-a-decreasing-sequence), since $-B$ is a translate of $B$. Hence $g$ is subadditive with $g(N)=0$ when extended by the same formula. Apply the [trimming inequality (9)](a-strict-lower-bound-at-the-four-digit-crossing.md#trimming-both-ends-of-a-subadditive-profile) with $h=J+1=o(N)$. For $1\le i\le J$ the weights $(1-1/N)^{i-1}-(1-1/N)^{N-i-1}$ converge uniformly to $1-e^{-1}>0$. Since $B_i\ge0$, (7) gives

~~~math
                N A(u)\ge c_0\sum_{i=1}^J B_i-o(d)                    \tag{8}
~~~

for an absolute $c_0>0$. This is where the small errors in the discrete volume inequality matter. The mixed count error used in (6) would be too large if paid on each initial test without the factor $i/N$.

## Choosing one multiplier for the average

Write $\tau_z=d|\ln|z||/H$, so $\sum_z\tau_z=2d$. We use (8) twice. Let $1\le X\le\ln T$ tend to infinity.

If at least $d/4$ of the $\tau_z$ are at most $1/X$, take $c=1$, $x=1$. On these roots $|\lambda_z|\le 2/X$. The first $\lfloor X\rfloor$ tests give $\sum_i B_i\gg dX$. As $N\asymp S/d\asymp m$, both $N^2 A(u)/S$ and $m^2 A(u)/S$ are $\gg X$.

Otherwise at least $d/2$ of the $\tau_z$ belong to $[1/X,8]$, since at most $d/4$ exceed eight. Take the sign $\sigma$ making $\sigma\ln|z|$ negative for at least $d/4$ of the roots in this range, and use $c=2$. On one such root put $x_z=(\ln2)/\tau_z$. For every $1\le i\le J$ the interval

~~~math
              |x-x_z|\le x_z/(8i)
~~~

lies inside $[1/32,2X]$. It gives $i|\lambda_z|\le1$ for sufficiently large $j$, including the rounding of $l$ since $JH/d=o(1)$. Thus this root contributes at least an absolute positive constant to $B_i$ on an interval of logarithmic length $\gg1/i$. We obtain

~~~math
               \int_{1/32}^{2X}\sum_{i=1}^J B_i\,\frac{dx}{x}
                                      \gg d\ln T .                    \tag{9}
~~~

For the first maximum in (1), integrate (8) with this same weight. Its uniform error integrates to $o(d)\ln(64X)=o(d\ln T)$. By (6), $N\asymp S/(dx)$, and therefore

~~~math
       \frac{N^2 A(u)}S\asymp \frac{N A(u)}{d x}.
~~~

The integral of this normalized quantity against $dx$ is $\gg\ln T$. Hence its maximum is $\gg(\ln T)/X$. Set $X=\sqrt{\ln T}$ to get the first claim in either case.

For the second maximum use $m^2 A(u)/S\asymp x N A(u)/d$. Integrating this quantity against $dx/x^2$ gives $\gg\ln T$ by the same estimates. This measure has bounded total mass. Set $X=\ln T$ to finish the proof.

The two maxima can be attained at different multipliers. The proof gives a growing margin for a family of shifts. It leaves the normalized excess for the single scalar $u=2$ unresolved.
