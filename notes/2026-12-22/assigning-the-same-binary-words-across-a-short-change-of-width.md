# Assigning the same binary words across a short change of width

## A test using partial assignments

Use the [two readings on one binary word](comparing-the-two-directions-of-a-change-of-minimizer.md#a-test-on-the-same-binary-words) at consecutive global minimizers. Write $n=2^j$, $`t=t_j=b_j`$, $\ell=\ln(1/t)$, $`F=G_j`$ and $`G=G_{j+1}`$ for their two polynomials. At width $m$ form the bipartite graph

~~~math
     J_m=\{(U\bmod F,U\bmod G):U=\sum_{i\lt m}u_iT^i,\ u\in\mathcal W_m\},
     \qquad \{0,1\}^m\subseteq\mathcal W_m\subseteq\{0,\ldots,63\}^m .
~~~

Both remainders can be read as weighted sums in [one prime cycle](comparing-the-two-directions-of-a-change-of-minimizer.md#the-two-marginal-kernels-and-their-intersection). Denote their sets of values by $A,B$. On a nonempty subset of $A$ assign each vertex one of its neighbors in $B$. Among these assignments maximize the square of the number assigned divided by the largest number assigned to any one vertex. Interchange the two sides as well. In formulas,

~~~math
   R_{A\to B}(m)=
      \max_{\substack{\varnothing\ne E\subseteq J_m
                      \\ \deg_E(a)\le1\ (a\in A)}}
             \frac{|E|^2}{\max_{b\in B}\deg_E(b)},\qquad
   D_m=\ln\frac{R_{A\to B}(m)}{R_{B\to A}(m)} .
~~~

**Theorem.** There is an absolute $\eta>0$ such that for every fixed $0\lt\gamma\lt\eta$ we can take

~~~math
                    s=\lceil n t^\gamma\rceil .
~~~

The uniform positive exponential bound for ordinary binary sums at every sufficiently large prime and every multiplier of order at least the bit length is equivalent to

~~~math
     \boxed{\displaystyle
       \sum_j\min_{\mathcal W_{2n},\mathcal W_{2n+s}}
               \frac{(D_{2n+s}-D_{2n})_+}{s t}<\infty .}                \tag{1}
~~~

One may restrict the choices at each width to the two full cubes with largest digit $1$ or $63$. Convergence for the **binary cubes alone** suffices. If the two polynomials coincide the graph is a matching and $`D_m=0`$. The test is open.

The interval here can be shorter than the one in the [largest fiber test](comparing-the-two-directions-of-a-change-of-minimizer.md#a-test-on-the-same-binary-words). The change of statistic allows us to use the degree savings on the two sides separately. We prove the following quantitative statements when $`t_j\to0`$. Use

~~~math
  h_i=\ln M(G_i),\quad d_i=\deg G_i,\quad
  Y_i=2^i(t_i-h_i),\quad Y=Y_j+Y_{j+1},
~~~

where $M$ denotes Mahler measure. Then uniformly over the sets of words and **all** $1\le s\le n$,

~~~math
   D_{2n+s}-D_{2n}=s(h_j-h_{j+1})
                    +O\left(\left(t^\eta+\frac{s}{n\ell}\right)Y\right).
                                                                    \tag{2}
~~~

The first error in (2) is absolutely summable after division by $st$ at the width in (1). The second comes from replacing the actual increments of the two log determinants by their limiting slopes. A formula retaining those increments appears in (8) below.

## A graph estimate

Suppose a probability law on the edges of a bipartite graph has marginal entropies in nats at least $`\ln|A|-e`$ and $`\ln|B|-e`$, where $e\ge0$. Then

~~~math
  \ln R_{A\to B}=\ln\min(|A|^2,|A||B|)+O(e+1),
  \qquad D_m=\ln|A|-\ln|B|+O(e+1).                                  \tag{3}
~~~

Indeed the first main term is an upper bound since $`|E|\le|A|`$ and $`\max_b\deg_E(b)\ge\max(1,|E|/|B|)`$. Take a maximal assignment under the quota $`q=\lceil |A|/|B|\rceil`$ at each $b$. Every edge has its first vertex assigned or its second vertex at quota. One of these two vertex sets has marginal probability at least $1/2$. Such a set on either side contains a fraction at least $\exp(-2(e+\ln2))$ of the vertices there. In fact if the fraction is $f$ and the probability $p$, conditioning on membership bounds the entropy by the log size of that side plus $\ln2+p\ln f$. The number assigned is thus at least $`|A|\exp(-2(e+\ln2))`$ in either case, since $`q|B|\ge|A|`$. Use $`q\le2\max(1,|A|/|B|)`$ to prove the first formula. Reversing sides gives the second.

## One probability law for both marginal supports

Suppose $`t_j\to0`$ and $2n\le m\le3n$. Use $`d_P=\deg P`$, $`H_P=\ln M(P)`$, $`f_P(w)`$ for log covolume of the first $w$ shifts and $`E_P(w)=f_P(w)-wH_P`$. For $P=F,G$ denote by $`\Pi_P`$ orthogonal projection off the fitting shifts at width $m$ in orthonormal coordinates, and put $`V_m(P)=\mathop{\mathrm{vol}}(\Pi_P[-1/2,1/2]^m)`$. We prove that a **single law on binary words** has, for both remainder variables $`Z_P`$, the bounds

~~~math
  \mathsf H(Z_P)\ge f_P(m-d_P)+\ln V_m(P)-O(t^\eta Y),\qquad
  \ln|\{U\bmod P:u\in\mathcal W_m\}|
             \le f_P(m-d_P)+\ln V_m(P)+d_P\ln64.                      \tag{4}
~~~

The upper bound follows by packing the cells in the projected cube, as in [the projected volume estimate (5)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). For the lower estimate we detail the changes to the [entropy construction at a minimum](a-support-lower-bound-at-the-minimum.md#a-recurrence-before-the-suffix).

Put $`L=\mathop{\mathrm{lcm}}(F,G)`$. From [the marginal and joint estimates (3)–(5)](comparing-the-two-directions-of-a-change-of-minimizer.md#the-two-marginal-kernels-and-their-intersection), for some absolute $\delta>0$,

~~~math
     H_L\le2t,\qquad E_L(3n)\ll Y,\qquad
      (d_F+d_G)\ell\ll t^\delta Y,\qquad \ell\ll Y\le3nt .            \tag{5}
~~~

Use the [early polynomial in the joint kernel (8)–(9)](comparing-the-two-directions-of-a-change-of-minimizer.md#a-bound-for-enlarging-the-joint-alphabet). Explicitly use penalty $\lambda=t^{1/8}$ on multiples of $L$ from $u=\lceil Yt^{-1/4}\rceil$ to $2u$. At equal consecutive codimensions there the minimizing lattices consist of fitting multiples of $Q$ divisible by $L$, with $d=\deg Q\ll Y/\ell$. It is monic with unit constant term. Put $q=\lceil Yt^{-1/2}\rceil=o(n)$. Denote the lattice of fitting shifts of $Q$ at $m$ by $`T_m`$ and the orthonormal projection off its span by $`P_m`$. The suffix length is $q$.

Apply the [two scales of random means](a-support-lower-bound-at-the-minimum.md#two-scales-of-random-means) and the [entropy estimate (12)](a-support-lower-bound-at-the-minimum.md#entropy-before-reduction-to-the-reading) to this one $Q$. For any prescribed center $`u_*\in[-\kappa/4,\kappa/4]^m`$, with $\kappa=t^{1/64}$ and $\sigma=t^{-1/64}$, these give signs $\epsilon$ whose projection $`Z=P_m\epsilon`$ satisfies

~~~math
   \begin{aligned}
    \mathsf H(Z)&\ge\ln\det T_m-d\ln2
                +\tfrac d2\ln(2\pi e\sigma^2)-O(t^{1/128}Y),
    \\ \mathbb E\|Z-P_m u_*\|^2&\le d\sigma^2(1+O(t^{1/128})).
   \end{aligned}                                                       \tag{6}
~~~

Indeed through (12) the linked argument uses only the early optimizing lattice and its successor, $d\ll Y/\ell$, the early and suffix lengths above, and $q=o(m)$. The weighted suffix estimate uses $\lfloor t^{-1/8}\rfloor$ for the enlarged block weight, with the two exponentially small errors bounded by $O(t^{1/32}Y)$. No final marginal is selected during this construction.

For each $P=F,G$ the fitting shift lattice $`M_P`$ is the full integer kernel for that reading. It minimizes log covolume plus $v=\ln\sqrt2$ times codimension there at width $m$, by [nesting from the defining equal pair](comparing-the-two-directions-of-a-change-of-minimizer.md#change-of-the-conditional-counts). Also $`T_m\subseteq M_P`$. Apply the [conditional entropy estimate (13)](a-support-lower-bound-at-the-minimum.md#the-cost-of-extra-relations) to (6) with each $`M_P`$ in turn. The projected extra relations form $`\Gamma=P_m M_P`$ of rank $`d-d_P`$ with $`\ln\det\Gamma=\ln\det M_P-\ln\det T_m`$. There is no further projected relation group. To recall the cancellation, at fixed sign reading modulo $P$ the possible $Z$ are in one translate of $2\Gamma$. Comparison with Gaussian masses centered at $`P_m u_*`$ bounds their conditional entropy, averaged over readings, by

~~~math
   \frac d2(1+O(t^{1/128}))+
   \frac{d-d_P}2\ln(2\pi\sigma^2)-(d-d_P)\ln2
      -\ln\det\Gamma+O(d e^{-c\sigma^2}).
~~~

This uses Poisson summation and weak stability of $e^v\Gamma^\vee$ by optimality of $`M_P`$, as in that proof. Subtracting from (6) gives at least $`\ln\det M_P-O(t^{1/128}Y+d_P\ell)`$ for the entropy of the sign reading at every prescribed center. In particular the degree charged here is the degree of the individual polynomial.

Independently for $P=F,G$ take $`U_P`$ uniform on $`\Pi_P[-\kappa/8,\kappa/8]^m`$ with a measurable lift $`u_P`$ in the indicated small cube. Use (6) at $`u_*=u_F+u_G`$. For a given $P$ condition on the other projected center $`U_{P'}`$. The entropy of $`U_P`$ is still $`\ln V_m(P)-O(d_P\ell)`$. Since $`\Pi_P=A_P P_m`$ for a contraction $`A_P`$, its value can be estimated by the projection of the sign word off $`M_P`$ minus $`\Pi_P u_{P'}`$. This projection is determined by the sign reading modulo $P$. The error is $`A_P(Z-P_m u_*)`$ up to sign, of mean squared norm $O(d\sigma^2)$ by (6). The [input volume argument](a-support-lower-bound-at-the-minimum.md#adding-the-input-volume) bounds the conditional differential entropy of $`U_P`$ given that reading and $`U_{P'}`$ by $`O(d_P\ell+d_P\ln(d/d_P))`$. In particular conditional densities exist since for each sign word and fixed other center the error is a translate of $`U_P`$ up to sign.

Add the resulting conditional mutual information to the bound at fixed centers. Removing the conditioning on $`U_{P'}`$ cannot decrease the discrete entropy. Since $`d_P\ln(d/d_P)\ll\sqrt{d_Pd}`$, (5) gives (4) with $\eta=\min(1/128,\delta/2)$ after passing from signs to bits. This last affine change preserves both entropies by torsion freeness.

## The actual increments of the determinants

By (3)–(5), with the same absolute $\eta$ decreased if needed,

~~~math
   D_m=f_F(m-d_F)-f_G(m-d_G)
                +\ln V_m(F)-\ln V_m(G)+O(t^\eta Y).
~~~

Indeed $1\ll t^\eta Y$ by (5). The [radial volume bounds (23)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) give, for $P=F,G$ and $0\le s\le n$,

~~~math
   |\ln V_{2n+s}(P)-\ln V_{2n}(P)|
      \ll d_P(1+\ln(1+Y/d_P))\ll t^\eta Y .                          \tag{7}
~~~

In detail the radial main term changes by $`O(d_P)`$ since the ratio of widths is bounded, and $`E_P(3n)\ll Y`$ by (3)–(4) of the marginal estimates. Use (5) to bound the remaining logarithm. Define

~~~math
           I_P(s)=f_P(2n+s-d_P)-f_P(2n-d_P).
~~~

Consequently

~~~math
          \boxed{ D_{2n+s}-D_{2n}=I_F(s)-I_G(s)+O(t^\eta Y).}          \tag{8}
~~~

For $s=\lceil nt^\gamma\rceil$, the error divided by $s t^{1+\eta'}$ is absolutely summable when $0\le\eta'\lt\eta-\gamma$. Indeed (5) of the [marginal estimates](comparing-the-two-directions-of-a-change-of-minimizer.md#the-two-marginal-kernels-and-their-intersection) gives $`Y/n\ll t_j-t_{j+2}`$. With $\rho=\eta-\gamma-\eta'>0$, sum $`t_j^{\rho-1}(t_j-t_{j+2})`$ by integration over the intervals $`[t_{j+2},t_j]`$, which overlap at most twice away from their endpoints.

To pass to limiting slopes, concavity of $`E_P`$ gives

~~~math
  0\le I_P(s)-sH_P
       \le\frac{s}{n}\big(E_P(2n-d_P)-E_P(n-d_P)\big)
       \ll\frac{sY}{n\ell}.
~~~

The last step is the [angular width comparison (7)–(8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error), using $`\ln(n/d_P)\gg\ell`$, $`E_P(2n)\ll Y`$ and (5). This proves (2).

## Proof of the series test

In the zero limit case (2) at $s=\lceil nt^\gamma\rceil$ gives an error $o(Y/n)$ after division by $s$. The [disjoint blocks in the largest fiber test](comparing-the-two-directions-of-a-change-of-minimizer.md#summing-only-over-changes) start with $`h_a\ge0.9t_a`$ and end with $`t_{b+1}\le t_a/2`$. On each such block $`\sum_{j=a}^b(h_j-h_{j+1})_+\ge0.4t_a`$ and $`\sum_{j=a}^b Y/2^j\ll t_a`$ with $`Y=Y_j+Y_{j+1}`$ inside the sum. Hence even taking the minimum in (1) leaves a positive absolute contribution per late block.

If the limit is positive, use the full alphabet through 63 at both widths. The [bounds at positive rate](comparing-the-two-directions-of-a-change-of-minimizer.md#summing-only-over-changes) give $`\ln(|J_m+J_m|/|J_m|)\ll Y`$ and marginal log sizes $`mH_P+O(Y)`$. The uniform edge law meets the hypothesis of (3) with $e=O(Y)$ by the fiber inequality (12) there. Since $Y\gg1$ by (3) of the marginal estimates, we obtain $`D_m=m(h_j-h_{j+1})+O(Y)`$. Here $s\asymp n$ and $`\sum_j(Y/n+|h_j-h_{j+1}|)\lt\infty`$ by those same estimates and telescoping. This proves (1).
