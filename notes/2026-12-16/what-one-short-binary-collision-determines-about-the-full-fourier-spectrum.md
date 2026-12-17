# What one short binary collision determines about the top of the full Fourier spectrum

Let $p$ be an odd prime, $x\in\mathbb F_p^\times$, and $n=\lceil\log_2p\rceil$. A fair binary word gives the sum of independent fair choices from $1,x,\ldots,x^{n-1}$. Write $\mu$ for its law and $Y_n(x)$ for the number of distinct sums. Its Fourier magnitude at $a$ is $A(a)=\prod_{j<n}|\cos(\pi a x^j/p)|$.

Suppose two distinct words agree using positions in an interval of span $D=o(n/\ln n)$. Trim and sign their difference to give a monic polynomial $Q$ with constant term $\pm1$, degree $D$ and coefficients in $\{-1,0,1\}$. Choose any monic irreducible factor $P$ of $Q$ for which $P(x)=0\bmod p$, and put $H=\ln M(P)$. Then at every such prime and multiplier, for every fixed $b>0$,
~~~math
 \frac1n\ln\frac{p}{\#\{a\in\mathbb F_p:A(a)\ge e^{-b}\}}
                    =\min(H,\ln2)+o(1).                               \tag{1}
~~~
The same conclusion holds for varying $b$ bounded below by a positive constant if $(D+1)b=o(n)$. On the left, the word uses *all* $n$ original positions. Both the polynomial and the marked factor can vary with the prime. The coefficient size of the factor, the sizes of the other factors and the multiplicity of the marked factor require no separate bounds. At the order threshold in the finite cyclic problem the marked factor is nontorsion for sufficiently large inputs: if it were $\Phi_t$, reduction has order at most $t$, and $t\ll\varphi(t)\log\log(3t)$ is incompatible with $\varphi(t)\le D=o(n/\ln n)$ and order at least $n$. Equation (1) itself needs no order condition. [Inverse totient bound, Rosser and Schoenfeld, Theorem 15](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.full)

There is also a lower bound on $Y_n(x)$ from the same collision. If $6/5\le M(P)\le2$, then for all sufficiently large inputs in this range
~~~math
                          Y_n(x)>\exp(0.18n).                          \tag{2}
~~~
The proof gives bounds for every value of $M(P)$, including values arbitrarily close to one. The estimates use the integer carries of $P$ and use the *given short collision* $Q$ to control the number of frequencies per carry record. Previous fixed-polynomial estimates had constants depending on the source, and the earlier finite trace estimate controlled a trajectory with zero carries. [Repeated-word estimates at a fixed source](../../research/lehmer-mahler-measure/when-repeated-fair-binary-words-have-the-homogeneous-gaussian-profile.md) · [Finite trace separation for an irreducible recurrence](../2026-12-15/the-last-nonzero-frequency-in-a-near-maximal-power-sum.md#exclusion-of-every-nonzero-frequency-above-the-transition)

## A finite inequality for repeated words

Allow a monic integer $Q$ of degree $1\le D\le m$ with coefficient one-norm $L$, at an arbitrary width $m$. Let $d=\deg P$, $e$ its multiplicity in $Q$, and keep the same definition of $A$ at width $m$. For integers $k\ge1$ let $C_{m,k}=p^{-1}\sum_a A(a)^{2k}$, the probability that two independent sums of $k$ fair words coincide. Write $\vartheta(t)=\sum_{j\in\mathbb Z}e^{-t j^2}$. Then
~~~math
 C_{m,k}\le
 (1+2D^eL)^d\max\{p^{-1},e^{-(m-D)H}\}
 m^{d/2}e^{(d-1)H}
 \vartheta(\pi^2 k e^{-2H})^{m-d}.                                   \tag{3}
~~~
There is always the bound $Y_m(x)\ge C_{m,k}^{-1/k}$: equality of each of the $k$ word pairs implies equality of their totals, and each single-pair collision probability is at least $1/Y_m(x)$.

For a frequency $a$, let $v_j$ be the centered lift of $ax^j/p\bmod1$ in $[-1/2,1/2)$. With $S$ denoting the forward shift on coordinates, its carry record consists of the integers $(P(S)v)_i$, $0\le i<m-d$. Any two frequencies with the same record give a real difference sequence $w$ satisfying the homogeneous $P$ recurrence. Extend it forward by this monic recurrence. Then $pw_j$ is integral and congruent to $(a-a')x^j\bmod p$ for every $j\ge0$. On the original window $|w_j|\le1$.

For every conjugate $z$ of a root $\alpha$ of $P$ define $B_z(T)=Q(T)/(T-z)^e$. Set $\lambda_z=(B_z(S)w)_0$. Since $(T-z)B_z$ is divisible by $P$ in $\mathbb C[T]$, $(B_z(S)w)_j=z^j\lambda_z$. Also $B_z(z)\ne0$ and $B_z$ vanishes at every other root of $P$. If all $\lambda_z$ vanish, the expansion of $w$ in the distinct exponential solutions of its recurrence gives $w=0$. Thus for distinct frequencies $\lambda_\alpha\ne0$ and all $\lambda_z$ are its conjugates.

Synthetic division of a polynomial of degree at most $D$ by any exact linear factor $T-z$ multiplies its coefficient one-norm by at most $D/\max(1,|z|)$. Starting from the leading end gives the bound for $|z|\le1$, and starting from the constant end gives it for $|z|>1$. Hence $\|B_z\|_1\le D^e L/\max(1,|z|)^e$. Reading the polynomial at the beginning and the end of the length-$m$ window bounds
~~~math
                    |\lambda_z|\max(1,|z|)^{m-D}\le D^e L.             \tag{4}
~~~
The multiplicity $e$ is necessary in the quotient defining $B_z$. Dividing just once would annihilate the desired component at a repeated root.

Write $O=\mathbb Z[\alpha]$. Synthetic division also gives $B_\alpha\in O[T]$, so $p\lambda_\alpha\in O$. Reading the same filter one site later gives $(\alpha-x)p\lambda_\alpha=0$ in $O/pO$. Multiplication by $\alpha-x$ on $O/pO\simeq\mathbb F_p[T]/(P)$ has a one-dimensional kernel: its nullity is $\deg\gcd(P,T-x)=1$. Consequently the multiplication matrix of $p\lambda_\alpha$ has rank at most one modulo $p$. Its nonzero integer determinant is divisible by $p^{d-1}$ by Smith normal form, giving
~~~math
                         |N_{\mathbb Q(\alpha)/\mathbb Q}
                                  (\lambda_\alpha)|\ge1/p.             \tag{5}
~~~
This proof also covers a multiple root modulo $p$.

Map a frequency in a fixed record to the vector $((B_z(S)v)_0\max(1,|z|)^{m-D})_z$, taking one coordinate from each conjugate pair. Differences lie in the real embedding space of dimension $d$. Equations (4) and (5) give diameter at most $D^e L$ in its maximum absolute-value norm and minimum separation at least $(e^{(m-D)H}/p)^{1/d}$. Packing disjoint norm balls gives at most
~~~math
             (1+2D^eL)^d\max\{1,p e^{-(m-D)H}\}                       \tag{6}
~~~
frequencies in the record. Its logarithmic prefactor is $O(D\ln(2DL))$, since $ed\le D$.

## The Gaussian sum of the integer records

Let $u_i$ be the $m-d$ coefficient rows of the shifted polynomials $T^iP$, and $\beta_i$ their successive Gram–Schmidt lengths in this order. For each integer record $c$, take the shortest real solution $v(c)$ to $\langle u_i,v\rangle=c_i$ for all rows. Successive orthogonal projection gives
~~~math
      \|v(c)\|^2=\sum_i\frac{|c_i-t_i(c_0,\ldots,c_{i-1})|^2}{\beta_i^2},
~~~
where $t_i$ is the reading of row $i$ on the shortest solution for the earlier rows. The one-dimensional Gaussian sum over a translated integer lattice is at most the unshifted sum, by the positive Fourier series from Poisson summation. Summing over the final integer and proceeding backwards bounds $\sum_c e^{-\pi^2 k\|v(c)\|^2}$ by $\prod_i\vartheta(\pi^2 k/\beta_i^2)$. Since $|\cos(\pi v)|\le e^{-\pi^2 v^2/2}$ on the centered interval, (6) times this Gaussian product bounds $pC_{m,k}$. [Jacobi theta transformation](https://dlmf.nist.gov/20.7.viii)

Each $\beta_i\ge M(P)$: its residual polynomial is $P$ times a monic polynomial of degree $i$, with coefficient Euclidean norm at least its Mahler measure by Jensen. Moreover
~~~math
              \prod_i\beta_i\le m^{d/2}M(P)^{m-1}.
~~~
Indeed the determinant of the Gram matrix of these shift rows equals the Gram determinant of the $d$-by-$m$ matrix $V$ whose columns are the residues of $1,T,\ldots,T^{m-1}$ modulo $P$ in the power basis. Their row spaces are orthogonal complements and the complementary maximal minors agree up to sign: the first $d$ columns of $V$ are the identity and the last $m-d$ columns of the shift matrix have a triangular unit minor. Multiply $V$ on the left by the square Vandermonde of the distinct roots of $P$. Its determinant has modulus at least one by integrality of the nonzero discriminant. Hadamard on the resulting rows $(1,z,\ldots,z^{m-1})$ gives the bound. With $m=d$ an empty product has value one. [Complementary minors and Gram bound](../2026-12-15/the-last-nonzero-frequency-in-a-near-maximal-power-sum.md#real-phases-and-the-volume-of-an-ellipsoid)

Poisson summation gives $\vartheta(t/r^2)\le r\vartheta(t)$ for $r\ge1$, by applying $\vartheta(t)=\sqrt{\pi/t}\,\vartheta(\pi^2/t)$. Use $r=\beta_i/M(P)$ for each row. The product of these ratios is at most $m^{d/2}e^{(d-1)H}$. This proves (3).

## Matching the exponent at the binary width

For $m=n$, assume $D\ln(2DL)=o(n)$. This implies $d\ln n=o(n)$, by splitting at $D=\sqrt n$. It also gives $DH=o(n)$ since $M(P)\le M(Q)\le L$. For every $k\ge1$ formula (3) implies
~~~math
 -\frac1n\ln C_{n,k}
 \ \ge\ \min(H,\ln2)-\ln\vartheta(\pi^2 k e^{-2H})
                         -O\left(\frac{D\ln(2DL)+d\ln n+1}{n}\right).
                                                                      \tag{7}
~~~
For (2) take $k=1$. By the theta transformation, $H-\ln\vartheta(\pi^2e^{-2H})=\tfrac12\ln\pi-\ln\vartheta(e^{2H})$ is increasing. At $H=\ln(6/5)$ the original expression exceeds $0.180$ using $\vartheta(t)\le1+2e^{-t}/(1-e^{-3t})$ and $t=25\pi^2/36$. The term tending to zero in (7) is independent of the chosen marked factor.

For the lower count in (1), use $V$ as above and the lattice $\Gamma=\mathbb Z^d+p^{-1}(1,x,\ldots,x^{d-1})^{\mathsf T}\mathbb Z$, of covolume $1/p$. Choose a fixed $0<R<1/4$ so that $\|V^{\mathsf T}t\|_2\le R$ implies the cosine product is at least $e^{-b}$, uniformly for $b\ge b_0>0$. This follows from $-\ln\cos(\pi v)\le C v^2$ for $|v|\le1/4$. Distinct lattice points in this ellipsoid give distinct frequencies by their initial centered coordinates. Some translate of the half-radius ellipsoid contains at least its volume times $p$ points by averaging, and subtracting one of its points puts the differences in the full ellipsoid. Writing $\kappa_d$ for the volume of the Euclidean unit ball gives the count at least
~~~math
      \max\{1,\ p\kappa_d(R/2)^d m^{-d/2}e^{-(m-1)H}\}.
~~~
Here $\kappa_d\ge(2/\sqrt d)^d$ by the inscribed cube. Thus the upper limit for the logarithmic rate is $\min(H,\ln2)+o(1)$.

In the other direction the count divided by $p$ is at most $e^{2kb}C_{n,k}$. When $e^{2H}b=o(n)$ take $k=\lceil\sqrt{e^{2H}n/b}\rceil$ in (7). Then $ke^{-2H}\to\infty$ and $kb=o(n)$. For signed $Q$, Jensen and Parseval give $e^{2H}\le M(Q)^2\le\|Q\|_2^2\le D+1$, proving (1) and the claimed widening range. The same reasoning gives (1) for any monic host satisfying $D\ln(2DL)=o(n)$ and $e^{2H}b=o(n)$.

Repeated sums also have a matching logarithmic rate. When $ke^{-2H}\to\infty$ and $d\ln(k+1)=o(n)$ under the same degree conditions, (7) and the ellipsoid argument with radius $R=c/\sqrt k$ give $-n^{-1}\ln C_{n,k}=\min(H,\ln2)+o(1)$. The product raised to power $2k$ is bounded below by an absolute positive constant on that ellipsoid.

## An integer relation basis for an arbitrary list

The Gaussian argument also gives a direct criterion for ordinary sums without choosing a polynomial. For a nonzero list $z\in\mathbb F_p^m$ take any $m$ linearly independent integral rows $u_i$ with $\langle u_i,z\rangle=0\bmod p$. Write $\beta_i$ for their successive Gram–Schmidt lengths. At any positive integer $k$ the ordinary subset count satisfies
~~~math
       \log |\{\langle z,\epsilon\rangle:\epsilon\in\{0,1\}^m\}|
           \ \ge\ \frac1k\left(\ln p-
                 \sum_{i=1}^m\ln\vartheta(\pi^2 k/\beta_i^2)\right).
                                                                      \tag{8}
~~~
Full rank makes every carry record contain at most one frequency because it determines all the centered readings. Apply the Gaussian sum bound and $Y_m\ge C_{m,k}^{-1/k}$. For example, if all rows have squared norm at most $s$ at the natural width, $k=\lceil s/4\rceil$ gives $\ln Y_n\ge(0.53n-O(1))/k$, since $\ln2-\ln\vartheta(\pi^2/4)>0.53$. Rows with larger lengths are permitted with the explicit cost in (8).

The estimates give exponential growth on the stated classes. They leave open a uniform positive exponent for eligible multipliers with arbitrarily small marked measure, or with no available relation basis satisfying a uniform bound in (8).
