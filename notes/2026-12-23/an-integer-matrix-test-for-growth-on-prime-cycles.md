# An integer matrix test for growth on prime cycles

## One threshold for integer matrices

Let $p$ be an $N$-bit prime, $P=\ln p$, and let $x$ have multiplicative order at least $2N^2$ modulo $p$. At side length $m$ test **all** integer matrices $A$ satisfying

~~~math
       A_{ij}\equiv\xi x^{i+j}\pmod p,\qquad
        0\le i,j\lt m,\qquad 0\ne\xi\bmod p .
~~~

The residues are constant on antidiagonals. In the Hankel version the **integers** must also be constant on antidiagonals.

**Question.** Is there a fixed positive integer $q$ such that at infinitely many bit lengths $N$, every input at $m=qN$ satisfies

~~~math
            \boxed{\displaystyle\det(p^2 I_m+AA^{\mathsf T})\ge p^{2m+1}\ ?}       \tag{1}
~~~

Only entries of absolute value below $p^{3/2}$ need be tested. Indeed the determinant divided by $p^{2m}$ is at least $`1+\sum_{ij}A_{ij}^2/p^2`$. Each side length gives a finite test.

**Theorem.** A positive answer is equivalent to uniform exponential growth of the ordinary subset sums at every sufficiently large prime and every multiplier of order at least the bit length. This holds also for the Hankel version, and with $256AA^{\mathsf T}$ in either version.

Write $`F_u=\tfrac12\ln\det(I_m+uAA^{\mathsf T}/p^2)`$ and let $`T_q(N)`$ and $`T_q^{\rm H}(N)`$ be the least $`F_1/P`$ at side $qN$ in the unrestricted and Hankel versions respectively. Test (1) asks for $`T_q(N)\ge1/2`$.

* Under growth, for each $\epsilon>0$ some fixed $q$ gives $`T_q(N)\ge1-\epsilon`$ for all sufficiently large $N$.
* Under failure, for every fixed $q$ we have $`T_q^{\rm H}(N)\to0`$. At each sufficiently large bit length a positive fraction of primes admit a Hankel example with $`F_{256}=o(1)`$.

Unconditionally put $`q_N=\lceil c(\ln N/\ln\ln N)^3\rceil`$ for fixed $c>0$, and $`b=(9c/(2\ln 2)-1)_+`$. Then

~~~math
         \liminf_N T_{q_N}(N)\ge\min(1,b),\qquad
         \liminf_N T_{q_N}^{\rm H}(N)\ge b .                            \tag{2}
~~~

Thus (1) holds for these widths whenever $c>(\ln 2)/3$. The cap at one for unrestricted lifts is necessary. Take integer representatives $`y_i,z_j`$ of $x^i,\xi x^j$ in $[p,2p)$ and $A=yz^{\mathsf T}$. Then $`F_1=P+\ln m+O(1)`$.

The proof gives a local converse. For all sufficiently large $N$, **any** violation of (1) with $m\ge 200N$ produces a nontorsion unit reducing to $x$, of degree at most $100P$ and log Mahler measure at most $0.8P/m$. For Hankel matrices the degree is below $3N$ and the bound is $3P/(4(m-3N))$.

## Two consequences of the minors

Let $r$ be the rational rank of $A$, and let $V,W$ be the Euclidean covolumes of its left and right integral kernels in their spans. We claim

~~~math
        e^{2F_1}\ge1+(2^r-1)p^{-2},\qquad
        F_u\ge\ln V+\ln W-P+\tfrac r2\ln u .                         \tag{3}
~~~

Every nonzero $j$-minor for $j\ge1$ is divisible by $p^{j-1}$ since subtracting integer multiples of one column makes the other columns zero modulo $p$. Thus each nonzero minor of $A/p$ has absolute value at least $1/p$. Each nonempty subset of $r$ fixed independent columns has at least one such minor. Sum the squared minors, including the empty one, by Cauchy–Binet.

For the other assertion take integral bases for the saturated column and row spaces, and their vectors of maximal minors $v,w$. Each vector has relatively prime coordinates by completion of a primitive basis to a unimodular basis. Its length is the covolume of the corresponding integral kernel. Indeed the exterior product of a basis of the orthogonal integral lattice and the Hodge dual of the given exterior product lie on the same line and are both primitive integer vectors. The matrix of $r$-minors of $A$ is a scalar times $vw^{\mathsf T}$ by factoring $A$ through the two bases. The scalar is a nonzero multiple of $p^{r-1}$ by primitivity. The size-$`r`$ term alone in the expansion of $`e^{2F_u}`$ is therefore at least $u^r V^2 W^2/p^2$.

## A bound at a variable price

Write $`h_D`$ for the least log Mahler measure of a nontorsion unit of degree at most $D\ge2$. This minimum exists by the coefficient bound in bounded degree. In particular $`h_D<\ln2`$ by the golden ratio. For $t>0$ set

~~~math
 \Lambda_w=\{v\in\mathbb Z^w:\sum_{i\lt w} v_i x^i=0\bmod p\},
 \qquad B_w(t)=\min_{L\subseteq\Lambda_w}
                    \left(\ln\det L+t(w-\mathrm{rank}\, L)\right)
~~~

over sublattices, including zero with determinant one. Both integral kernels in (3) are in $`\Lambda_m`$. Therefore

~~~math
       F_u\ge 2 B_m(t)-P+r(\tfrac12\ln u-2t).                         \tag{4}
~~~

Assume $D\ge\lfloor P/t\rfloor$, $m\ge2\lfloor P/t\rfloor+1$, and that every cyclotomic polynomial vanishing at $x$ modulo $p$ has degree greater than $\lfloor P/t\rfloor$. Then

~~~math
       B_m(t)\ge\min(P,mh_D,mt/2).                                   \tag{5}
~~~

Here are the details. Choose the greatest-rank minimizer at every width $w$ and let $`k_w`$ be its codimension. By the [minimizing span argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), the costs increase weakly, bounded above by $P$ by testing the full kernel. The two shifts of a minimizing lattice embed into the next one. Thus once the span is nonzero its dimension increases by at least one and the codimensions decrease weakly.

Suppose $`B_m(t)<P`$, and put $K=\lfloor P/t\rfloor$. At each of the last $K+1$ widths the codimension lies in $[1,K]$ and the span is nonzero. Take the last $`w<m`$ with $`k_w=k_{w+1}=k`$. Subsequent strict decreases give $m-w\le k$. By the cited argument the optimizer at $w$ consists of the fitting multiples of a primitive integral polynomial $G$ of degree $k$ with nonzero endpoints and $G(x)=0\bmod p$. Indeed equality of successive codimensions gives the span, and the lattice is saturated in $\mathbb Z^w$ since its saturation index divides $p$ and its determinant is below $p$. Gauss's lemma gives the integral shift basis.

Jensen on each orthogonalized shift gives

~~~math
         B_m(t)\ge (w-k)\ln M(G)+tk
                      \ge m\min(\ln M(G),t/2).
~~~

The orthogonalized vector is $G$ times a monic real polynomial, so its Euclidean coefficient norm is at least $M(G)$. If $`\ln M(G)<\ln2`$, the two endpoints are units and a factor vanishing at $x$ gives a nontorsion unit by the cyclotomic exclusion. This proves (5), including the case $\ln M(G)\ge\ln2$.

At $t=\ln4$ we can take $D=N$ and any $m\ge N$. Indeed $`K<N/2`$, and a cyclotomic index $j$ here must be at least $2N^2$, so $\varphi(j)\ge\sqrt{j/2}\ge N$. Thus

~~~math
     \boxed{\displaystyle F_{256}\ge
                      \min\big(P,(2m h_N-P)_+\big)\qquad(m\ge N).}     \tag{6}
~~~

For $u=1$ and $`F_1<P/2`$, (3) gives $`r<3N`$. Taking $t=1/100$ in (4) gives $`B_m(t)<3P/4+3N/100<0.8P`$ for large $N$. If $m\ge200N$ this is below $mt/2$. The polynomial in the proof of (5) gives the claimed unit with $`\ln M(G)<0.8P/m`$. For the cyclotomic exclusion here and below we use

~~~math
       j/\varphi(j)\le\zeta(2)\prod_{\ell\mid j,\ \ell\ {\rm prime}}(1+1/\ell)
                         \le 2(1+\ln j).
~~~

Indeed the last product sums reciprocals of squarefree divisors. Thus $\varphi(j)/N$ tends uniformly to infinity for $j\ge2N^2$.

## A recurrence from a Hankel matrix

For $`A=(a_{i+j})`$ with $`r<m`$ there is a primitive homogeneous integral polynomial $G(X,Y)$ of degree $r$ such that

~~~math
          G(x,1)=0\bmod p,\qquad
          F_1\ge 2(m-r)\ln M(G(X,1))-P .                            \tag{7}
~~~

This works at every value of $`F_1/P`$. Set $n=2m-2$ and define a linear functional $L$ on the rational homogeneous forms of degree $n$ by $`L(X^i Y^{n-i})=a_i`$. Write $`S_i`$ for the forms of degree $i$ and

~~~math
       K_i=\{f\in S_i:L(fg)=0\text{ for every }g\in S_{n-i}\},
               \qquad b_i=i+1-\dim K_i .
~~~

Transposition gives $`b_i=b_{n-i}`$, and $`b_{m-1}=r`$. Let $d$ be the first index with $`K_d\ne0`$, so $1\le d\le m-1$. For $`d\le i<n`$, $`K_{i+1}`$ contains $`XK_i+YK_i`$, of dimension at least $`\dim K_i+1`$ by comparison of highest $X$ powers. Thus $`b_i`$ is nonincreasing from $i=d-1$ on. Since $`b_{d-1}=b_{n-d+1}=d`$, the entire intervening interval has value $d$. Hence $d=r$, $`K_r`$ is a line and its primitive generator $G$ gives $`K_{m-1}=G S_{m-1-r}`$ by dimension.

Testing against $Y^{n-r}$ and reducing modulo $p$ gives $\xi G(x,1)=0$. The integral kernel has a basis of $m-r$ shifts of $G(X,1)$ by Gauss's lemma, allowing zero padding at either end. Its log covolume is at least $(m-r)\ln M(G(X,1))$ by the same orthogonalization. Since $V=W$, (3) proves (7). If $`F_1<P/2`$ and $m\ge200N$, strip off powers of $X$ after setting $Y=1$. The remaining polynomial has log measure below $`3P/(4(m-3N))<\ln2`$ and vanishes at $x$. The cyclotomic exclusion applies to degree $`r<3N`$, proving the stated local conclusion.

## The constants and the converse

By [the degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution), for each fixed $C>0$,

~~~math
       h_{\lceil CN\rceil}\ge (9/4-o(1))(\ln\ln N/\ln N)^3 .
~~~

Indeed bounded degrees have a fixed positive minimum and the explicit function decreases eventually. On any subsequence where $`F_1/P`$ stays bounded, $r=O(N)$ by (3). At $`m=q_NN`$ take any fixed small $t>0$ and $D=\lceil N/t\rceil$. Eventually $mt/2>P$ and (4)–(5) give the first bound in (2) upon letting $t$ decrease to zero after taking the lower limit. For Hankel lifts (7) gives $\ln M(G(X,1))=O(N/m)=o(1)$. The same exclusion supplies a nontorsion factor of degree $O(N)$, giving the second bound since $r/m\to0$.

By the [unit criterion](doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum), under growth all $`h_D`$ have a common positive lower bound. If $`F_1<P`$ then $`r<4N`$ by (3). Choose $t>0$ fixed so small that $8Nt\le\epsilon P$ at all large bit lengths. Then choose a fixed $q$ large enough that (5) gives $`B_{qN}(t)=P`$ with $D=\lceil N/t\rceil$. By (4), $`F_1\ge(1-\epsilon)P`$.

Conversely, under failure and for fixed $q$ take a fixed nontorsion unit $\alpha$ of log measure $`H<(\ln2)/(4q)`$ by the same criterion. At each sufficiently large bit length a positive fraction of primes have a reducing root by [prime realization](one-prescribed-width-for-the-tauberian-rank-test.md#realizing-a-competitor-at-many-primes) at fixed degree. Explicitly the prime ideal theorem in the fixed field gives order $2^N/N$ prime ideals in the dyadic interval. Those of higher residue degree account for $`O_\alpha(2^{N/2})`$, and a rational prime occurs at most $d=\deg\alpha$ times. Each degree-one ideal supplies a reducing root. Discard primes dividing any norm of $\alpha^j-1$ for $1\le j\le2N^2$. The sum of the logs of these nonzero absolute norms is $`O_\alpha(N^4)`$, so this discards a negligible fraction. At a remaining prime the [trace construction (4)](a-sharp-determinant-threshold-for-products-of-two-power-lists.md#constructing-a-lift-of-small-rank) at $m=n=qN$ gives $A/p$ of rank at most the fixed degree $d$, with entries bounded by

~~~math
                      2d\exp((2qNH-P)/d)=\exp(-\Omega_\alpha(N)).
~~~

Thus $`F_{256}=o(1)`$ by the Frobenius norm bound, proving the dichotomy and both versions of the equivalence. Whether a fixed multiplier in (1) suffices remains open.
