# Ordinary binary words on many separated blocks

## The cost of each gap

Let $p$ be an $n$-bit prime and let $x$ have order at least $n$ in its multiplicative group. Use the original powers with an independent binary choice at each selected position. Write

~~~math
  A_I=\sum_{i\in I}\{0,x^i\},\qquad
  S(I)=\ln|A_I|,\qquad
  R(I)=-\ln\max_y\Pr\left(\sum_{i\in I}\xi_i x^i=y\right),
~~~

where $`\xi_i`$ are independent fair bits. Use subscripts $v$ for $I=[0,v)$ and put $`S=S_n`$, $s=S/n$. Intervals contain only integers.

Take any ordered list of $r\ge1$ disjoint intervals in $[0,n)$ with lengths $`v_i\ge1`$ and gaps $`g_i\ge0`$ between successive intervals. Write $I$ for their union. There is no upper bound on $r$ other than fitting in the word. The map from the **distinct values** of the individual blocks to their sum is

~~~math
         (a_i)_{i=1}^r\longmapsto\sum_{i=1}^r x^{u_i}a_i,
              \qquad a_i\in A_{v_i},
~~~

where $`u_i`$ are the left endpoints. Write $F(I)$ for the logarithm of its largest fiber. This uses the specified subdivision of $I$ even when some gaps are zero.

First use the [retained indices and near-minimizers](long-progressions-in-many-directions-in-the-original-binary-sums.md#one-set-of-starting-points-for-every-step). Thus $n=2^j$, the minimum $`s_j`$ of $s$ tends to zero, $`i^3s_i\ge j^3s_j`$ for $`j<i\le2j`$, and $`s\le(1+O(1/j))s_j`$. Let $H$ be the log Mahler measure of the lifted unit and set $X=S-nH$, $W=Xs^{1/3}/\ln(1/s)$. Then

~~~math
       \boxed{\displaystyle
          F(I)\le \sum_{i\lt r}(X-g_i H)_++O((r-1)W).}                 \tag{1}
~~~

For either $D=S$ or $D=R$, always

~~~math
                     D(I)\ge \sum_i D_{v_i}-F(I).                   \tag{2}
~~~

For support, count tuples. For the largest atom, add at most $\exp(F(I))$ products of the individual block probabilities. This extends the [one-gap comparison](deleting-an-interval-from-the-ordinary-subset-sums.md#one-missing-interval) to an upper bound on every fiber through arbitrarily many cuts. Small blocks need no extra hypothesis in (1).

## The transition at the leading rate

Now assume only that

~~~math
           s\sim \frac94\left(\frac{\ln\ln n}{\ln n}\right)^3 .
~~~

This part applies at every input at that rate. Put

~~~math
      B=2S_n-S_{2n},\qquad \rho=(S_n-B)/n,\qquad
      \ell=\ln\ln n,\qquad \tau=(\ell/\ln\ell)^3 .
~~~

We have $B=n^{1+o(1)}$, $B=o(S)$ and $\rho\sim s$. For arbitrary blocks

~~~math
          F(I)\le\sum_{i\lt r}(B-g_i\rho)_++o((r-1)B),                 \tag{3}
~~~

where the error is zero if $r=1$. If **all** gaps satisfy $`g_i\rho\ge(1+\epsilon)B`$ for fixed $\epsilon>0$, then $F(I)=0$ for all sufficiently large inputs. All tuples give different sums.

If $`\min_i v_i/(B\tau)\to\infty`$, we have the matching estimates

~~~math
 \boxed{\begin{aligned}
       D(I)&=\rho\sum_{i=1}^r v_i+B
                         +\sum_{i\lt r}\min(B,g_i\rho)+o(rB)
                              &&(D=S,R),
       \\ F(I)&=\sum_{i\lt r}(B-g_i\rho)_++o(rB).
 \end{aligned}}                                                     \tag{4}
~~~

The gaps need not be equal. Neither the number of selected positions nor the number of intervals needs to be fixed before choosing the prime and multiplier. The earlier [periodic estimates](../2026-12-23/periodic-subset-sums-of-short-blocks-at-every-spacing.md#a-finite-theorem-at-the-same-primes) treat a different range of inputs with equal blocks and equal spacings.

In particular, take any $\omega\to\infty$ sufficiently slowly that $\omega s\tau\to0$. A union of equally spaced blocks of common length $\lceil\omega B\tau\rceil$ can be chosen with

~~~math
 \boxed{\displaystyle
         |I|\le (1+o(1))\omega S\tau=o(n),\qquad
         R(I)\sim S(I)\sim S,\qquad F(I)=0.}                         \tag{5}
~~~

This gives a lower bound of $\exp((1-o(1))S)$ for the number of distinct ordinary sums on that subset alone. The all-prime results (3)–(5) are conditional on the indicated asymptotic rate. They do not establish that such inputs exist.

## A finite estimate for the largest fiber

Here it suffices to have an algebraic unit $\alpha$ of degree $d\le n/2$ whose minimal polynomial vanishes at $x$ modulo $p$, with $H=\ln M(\alpha)$ satisfying

~~~math
                    3nH+d\ln(4n)<\ln p.                             \tag{6}
~~~

In the power basis of $O=\mathbb Z[\alpha]$ let $T$ be multiplication by $\alpha$, $`U_v`$ the matrix of the first $v$ power columns, and

~~~math
      C_v=\ln\mathop{\mathrm{vol}}_d(U_v[-1/2,1/2]^v),\qquad
      G_v=\tfrac12\ln\det(U_v U_v^{\mathsf T})\qquad(v\ge d).
~~~

Write $f(g)$ for the log largest fiber of $(a,b)\mapsto a+x^{n+g}b$ on $`A_n^2`$, for $0\le g\le n$. Then

~~~math
 \begin{aligned}
          F(I)&\le\sum_{i\lt r} f(g_i),
          \\ f(g)&\le(C_n-nH-gH)_++O\big(d(1+C_n/n)\big),
          \\ f(g)>0&\quad\Longrightarrow\quad
             gH\le C_{2n}-nH+\tfrac d2\ln(8n)-G_n .
 \end{aligned}                                                       \tag{7}
~~~

In fact the first line needs no algebraic lift. Prescribe the total and determine the block values in order. Given the preceding values, multiply the remaining equation by $`x^{n-v_i-u_i}`$. The current block now ends at $n$, and the later positions begin at $`n+g_i`$. The current value lies in $`A_n`$, and the later sum after removing $`x^{n+g_i}`$ lies in $`A_n`$ as well. Thus there are at most $`\exp(f(g_i))`$ choices for the current block value. The last is determined.

For the other two lines, (6) lifts every equality in this two-block map to $O$. Indeed any nonzero difference has absolute norm at most $e^{3nH}(4n)^d$, and reduction to zero would make its norm divisible by $p$. In particular distinct block values have distinct lifts and each has just one lift among the binary readings. Subtract one pair in a given fiber from every pair there. The right differences $z\in O$ are all distinct, and both $z$ and $T^{n+g}z$ are signed words on $n$ positions.

Use the [Lewis matrices and invariant span argument](the-affine-overlap-of-steps-from-the-growth-of-two-binary-words.md#counting-pairs-by-a-lattice-of-relations) in one power space. Denote by $`M_v`$ the Lewis matrix of $`U_v`$. We use $`\tfrac12\ln\det M_v\le C_v`$ and the fact that a signed reading of length $v$ has norm at most $2\sqrt d$ in the metric $`M_v^{-1}`$. Put

~~~math
              Q_v=M_v^{-1}+(T^{n+g})^{\mathsf T}M_v^{-1}T^{n+g}.
~~~

The log covolume of $O$ in this metric is at least

~~~math
                      -C_v+(n+g)H.                                 \tag{8}
~~~

Indeed the increase over the first metric is half the sum of $\ln(1+\sigma^2)$ over the singular values of $T^{n+g}$ in that metric. The product of the singular values exceeding one dominates the product of expanding eigenvalue moduli, by the spectral radius on an exterior power.

For clarity, in $`Q_n`$ the log norms of the exterior powers of $T$ are at most $`O((C_n+d)/n)`$. In $`M_n^{-1}`$ this follows from monotonicity of the Lewis matrix and concavity in the length of its log determinant, as in the linked argument. For $`Q_n`$ restrict the action on two copies to the invariant graph of $T^{n+g}$. Adding successive translates of a minimum log covolume sublattice and saturating therefore changes its log covolume upwards by at most $`O(d(C_n+d)/n)`$. The resulting span, being invariant, is zero or the whole space by irreducibility. Thus the minimum, including the zero sublattice, is bounded below by

~~~math
                   \min(0,-C_n+(n+g)H)-O(d(C_n+d)/n).
~~~

All the differences $z$ are in the $`Q_n`$ ball of radius $\sqrt{8d}$. By the [Gaussian bound (13)](deleting-an-interval-from-the-ordinary-subset-sums.md#from-invariant-subspaces-to-every-lattice) at threshold zero and fixed small width, their log count is at most the negative of this minimum plus $O(d)$. This proves the second line of (7).

If a nonzero difference $z$ occurs, all $n$ columns $T^i z$ for $`0\le i<n`$ have $`Q_{2n}`$ norm at most $\sqrt{8d}$, since their two readings now fit in $2n$ positions. In orthonormal coordinates the product of the $d$ singular values of the matrix of these columns is at most $(8n)^{d/2}$ by the arithmetic-geometric mean inequality. The same product equals $`\det_{Q_{2n}}(zO)\exp(G_n)`$, where the determinant denotes covolume. Indeed the columns are the image of $`U_n`$ under multiplication by $z$, whose power basis images form a basis of $zO$. Its index in $O$ is at least one, so (8) proves the last line of (7).

## Applying the finite estimate

At retained lengths the [uniform volume estimate (3)](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) for the identity image gives $`C_n=S+O(W)`$, and $d\ll W$, $H\sim s$, $d\ln n=o(n)$. Thus (6) holds and (7) proves (1).

At the leading rate use the [degree and native count comparison](../2026-12-23/the-first-injective-shift-of-ordinary-subset-sum-differences.md#the-native-count-fixes-the-logarithmic-size). This supplies a lift with $H\sim s$, $\ln d\sim\ln n$ and $d\ln n=o(n)$, so (6) holds. With $`B_*=(d/2)\ln n`$ the comparison gives

~~~math
       S_v=vH+B_*+o(B_*)\quad(v=n,2n),\qquad
       B\sim B_*,\quad B=o(S),\quad \rho=H+o(B/n).
~~~

For $v=n,2n$ we also have

~~~math
                  C_v=G_v+o(B)=vH+B+o(B).
~~~

Indeed the zonotope volume is the sum of the absolute maximal minors, while $`\exp(G_v)`$ is their Euclidean norm. The log difference is at most $\tfrac12\ln\binom vd=o(B)$. Also $`S_v\le C_v+d\ln2`$ by attaching unit cubes to the integral readings using the first $d$ columns. Finally $`G_v\le vH+(d/2)\ln v`$ by evaluating the columns at the conjugates of $\alpha$ and applying Hadamard. The evaluation matrix has absolute determinant at least one by integrality of the nonzero discriminant.

The second line of (7) now gives (3). Its last line gives $gH\le B+o(B)$ whenever $f(g)>0$, proving the injectivity assertion. In particular for the integer

~~~math
           g_* = 1+\left\lfloor
            \frac{C_{2n}-nH+(d/2)\ln(8n)-G_n}{H}\right\rfloor
                    \sim B/\rho
~~~

all gaps at least $`g_*`$ give injectivity for sufficiently large inputs.

By the [full leading excess (1)](the-full-leading-excess-at-the-cubic-threshold.md#binary-readings-at-bounded-powers), uniformly over all lengths $v$ between $`\min_i v_i`$ and $n$ under the hypothesis of (4),

~~~math
                        D_v=v\rho+B+o(B)\qquad(D=S,R).
~~~

Indeed $\ln v\sim\ln n$ as $B=n^{1+o(1)}$, and $v/(B\tau)\to\infty$. Use the theorem with one unit and multiplicity one. All individual binary partitions transfer exactly by (6).

Insert these estimates in (2) and (3) to get the lower bound in (4). For the matching upper bound, join successive blocks into one cluster whenever the intervening gap has $`g_i\rho\le B`$. The sumset in each cluster is contained in the ordinary word on its entire span, after translation of exponents. Add the corresponding log counts. Each cluster costs $B$ plus $\rho$ times its span and $o(B)$ error. This gives the stated upper bound for $S(I)$ and hence for $R(I)$. The largest fiber is at least the average, so its lower bound also follows.

To prove (5), use blocks of length $v=\lceil\omega B\tau\rceil$ and gaps $`g_*`$. Since $`v=o(g_*)`$ and $`g_*=o(n)`$, the number of whole blocks that fit is asymptotic to $n\rho/B\sim S/B$. Their values combine injectively and each contributes $B+o(B)$ to both log support and minus log largest probability. This proves all three assertions.
