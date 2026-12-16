# A uniform width for realizing every slope with palindromic binary sums

Put $Q=\ln p$ for a sufficiently large prime $p$ and $D=(\ln Q/\ln\ln Q)^3$. For $x\in\mathbb F_p^\times$ write $r=\operatorname{ord}_p(x)$. Let $C_N(x)$ be the set of sums of the first $N$ powers, starting at one, with binary digits symmetric about $(N-1)/2$. When $\varphi(r)>2Q$, there is an absolute implied constant in both of the following bounds at **every prime**.

* At some odd width $N\ll QD\sqrt{\ln(2D)}$ one has $|C_N(x)|>\sqrt p$. At this same width **every** nonzero residue is a ratio of two nonzero differences of palindromic sums. In particular the prescribed slope $i_p^2=-1$ occurs whenever $p\equiv1\pmod4$.
* At some odd width $N\ll QD(\ln Q)^{3/2}$ one has $C_N(x)=\mathbb F_p$. All larger odd widths also give full coverage.

For every $r\ge\lceil\log_2p\rceil$ the conclusions hold after multiplying the respective width bounds by $\exp(2Q/\varphi(r))$. This factor is bounded by a fixed power of $\ln Q$ throughout that range. Thus the square-root threshold and full coverage both take at most $(\ln p)^{1+o(1)}$ sites, uniformly including every originally eligible order. Order greater than $\sqrt p$ satisfies the sharper bounds above for large $p$. At orders greater than $\sqrt p$, a constant multiple of $\ln p$ for the square-root or the Gaussian-slope test remains open. At the eligible lower endpoint, primorial orders can force both tests to take $(\ln p)(\ln\ln p)^{0.7345453\ldots+o(1)}$ sites. [First thresholds at primorial orders](the-first-binary-and-gaussian-thresholds-at-primorial-orders.md) [Gaussian-slope criterion and sharp width at small algebraic units](when-differences-of-palindromic-binary-sums-realize-every-slope.md)

## Finding a prefix with short integer representatives

Take $w=1+2Q/\varphi(r)$, $k=2$, and use the two distinct marks $x,x^{-1}$. In the stated order ranges they are distinct for large $p$. Write $h\le1/2$ for a positive lower bound on $\ln M(P)$ over all nontorsion integral unit minimal polynomials of degree at most $2Q$ vanishing at $x$ modulo $p$. The same bound holds at $x^{-1}$ by reversing the polynomials. If the list is empty, take $h=1/2$. One can always take $h=c/D$ for sufficiently small absolute $c>0$, using Dobrowolski's degree bound and finiteness in bounded degree. The proof allows any larger verified local bound. Set $m=\lceil 8Q/h\rceil$. [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

Use the integral kernel lattice $L_t$ of evaluation at the two marks on $t$ coefficients, for $1\le t\le m$. There is a prefix $2\le t\le m$ for which $(e^{-w}L_t)^*$ is weakly stable, meaning every sublattice has determinant at least one. We recall the finite prefix argument to keep its parameter dependence explicit. The stable filtration of $L_t$ at log-slope $w$ has high codimension $q_t\le 2Q/w$, since the lattice is integral and its determinant is at most $p^2$. A prefix of zero high codimension has the asserted dual property. At $t=1$ the lattice is $p\mathbb Z$, and $w<Q$ here for all sufficiently large primes under consideration.

If every high codimension is positive, the last consecutive equality of the $q_t$ after $t>\lfloor 2Q/w\rfloor$ supplies a nonconstant primitive common polynomial $P_0$ for the corresponding low subspace. Its degree is at most the common codimension $q\le 2Q/w$. If it misses $s$ of the $k=2$ residue marks, the determinant comparison gives

```math
          (2-s)Q>(m-2q)\ln M(P_0)+wq .                              \tag{1}
```

Briefly, padding the low spaces and multiplying them by $T$ make their codimensions nonincreasing once a low direction occurs. An equal pair gives the space consisting of the polynomial multiples of $P_0$ in the prefix; the subsequent strict drops show that this prefix has length at least $m-q$. On the saturated low lattice the surviving $s$ evaluations have image of size $p^s$ by Vandermonde on the cofactor powers. The low covolume is at least $p^s M(P_0)^{m-2q}$ and the high slopes exceed $w$. These arguments require $m>4\lfloor2Q/w\rfloor+4$ and at least two cofactor positions, both ensured here. [Joint filtration, last equal pair and determinant inequality](../../research/lehmer-mahler-measure/how-many-multipliers-can-preserve-the-same-binary-collisions.md#joint-binary-support-in-a-product-of-prime-cycles)

Equation (1) forces $s<2$ and $\ln M(P_0)<2Q/m$, since $w>4Q/m$. An irreducible factor through one mark has degree at most $q<\varphi(r)$ and cannot be cyclotomic. Indeed a root of $\Phi_j$ modulo $p$ has order dividing $j$, so $\varphi(r)\le\varphi(j)$. Its leading and constant coefficient must be units by $M(P_0)<e^{h/4}<2$ and by the mark being nonzero. Its degree is at most $2Q$ and its logarithmic measure less than $h$, a contradiction. This proves the existence of the prefix.

## Bounding the cost of the large digits

Write $c_j=x^j+x^{-j}$ and let $A=\{\sum_{j=1}^t b_j c_j:b_j\in\{0,1\}\}$. Let $B A$ stand for the repeated sumset, so that its digits range from $0$ to $B$. The covering theorem of Letwin, Reis and Rothvoss gives, for every real $s\ge2$, a representative $z\in\mathbb Z^t$ of each joint residue with

```math
                  \sum_j |z_j|^s \le t(C e^w\sqrt s)^s .           \tag{2}
```

Indeed the covering radius of $e^{-w}L_t$ in the $\ell^s$ norm is at most an absolute constant times $\mathbb E\|G\|_s\le C\sqrt{s}\,t^{1/s}$ for a standard Gaussian vector $G$. Each coset has an integral starting representative by Vandermonde at the two distinct marks. Project its two evaluations by $(a,b)\mapsto xa+x^{-1}b$ to obtain exactly the coefficients on $c_1,\ldots,c_t$. Thus (2) also represents every trace residue. [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4)

Choose $s=C_1\ln(2+1/h)$, with the absolute constant $C_1$ sufficiently large, and $b=\lceil 4 C e^w\sqrt s\rceil$. Write $z_j=(2b+1)v_j+u_j$, $|u_j|\le b$. For $v_j\ne0$ one has $|z_j|\ge (b+1)|v_j|$, hence $\sum_j|v_j|\le t4^{-s}$. With $q=4^{-s}$ the number of quotient vectors is at most $\exp(C_2 t q\ln(2/q))$. For example multiply their count by $q^{qt}$ and bound the result by the full generating function $((1+q)/(1-q))^t$. Since $t\le m\le9Q/h$, the choice of $C_1$ makes this count at most $e^{Q/8}$. The remainders yield just a translate of $(2b)A$. Covering all $p$ residues therefore gives

```math
              |(2b)A|\ge p^{7/8},\qquad 2b\ll e^w\sqrt{\ln(2+1/h)} .       \tag{3}
```

For full coverage one can instead use the $\ell^\infty$ covering radius. The Gaussian expected maximum is $O(\sqrt{\ln(2t)})$, so for an integer $B\ll e^w\sqrt{\ln(2m)}$ the full box gives $BA=\mathbb F_p$ by translation.

## Turning the digit range into ordinary binary words

For any sequence of nonzero scalars $s_1,\ldots,s_l$ put $U_0=\{0\}$ and $U_j=U_{j-1}+s_j A$. For any positive integer $B$ and $J=\ln|BA|$, Plünnecke's inequality gives

```math
                  \ln|U_l|\ \ge\big(1-(1-1/B)^l\big)J .            \tag{4}
```

In fact $|BA|\le |U_{j-1}|(|U_j|/|U_{j-1}|)^B$. This follows by applying the inequality with first set $U_{j-1}$ and summand $s_jA$: a nonempty subset of the first set plus $B$ copies of the summand contains a translate of $Bs_jA$. Rearrangement and induction prove (4). Each step uses a new copy of the **original** $A$, so the total number of sites is linear in $l$. [Petridis, Plünnecke's inequality](https://arxiv.org/abs/1101.2532)

To realize $U_l$, choose $h_j$ equal to $(2t+3)j$ or $(2t+3)j+1$, with $s_j=c_{h_j}\ne0$. Two consecutive $c_h$ cannot both vanish because $x^2\ne1$. For $1\le v\le t$ the identity $c_{h_j}c_v=c_{h_j+v}+c_{h_j-v}$ uses two distinct positions and different $v$ give disjoint pairs. The intervals for different $j$ are disjoint. Choosing both positions together produces every member of $U_l$ in an ordinary trace-sum set on indices $1,\ldots,R$ with $R\le(2t+3)l+t+1$. Multiplication by $x^R$ turns that trace word into an ordinary palindrome of width $2R+1$ with zero center. Equal field values at different positions do not affect this construction.

Apply (4) to (3) with $B=2b$, $l=2B$. The result is $\ln|U_l|\ge(1-e^{-2})(7/8)Q>Q/2$. For any nonzero $z$, pigeonholing $(u,v)\mapsto u+zv$ on the square of the palindrome set now gives $z\in (C_N-C_N)/(C_N-C_N)$ with both differences nonzero. This proves the width bound $O((Q/h)e^w\sqrt{\ln(2+1/h)})$. Taking $h=c/D$ gives the first assertion.

For full coverage use the entire box $BA=\mathbb F_p$ and $l=\lceil B\ln(4Q)\rceil$. Equation (4) gives $|U_l|\ge e^{-1/4}p>p/2$. Use two strings of $l$ disjoint intervals of the form already constructed, choosing the scalar nonzero separately for each interval. Each string has more than $p/2$ possible sums by the same argument. The sum of these two sets fills the prime field, and all bits still occupy disjoint positions. This gives width $O((Q/h)e^w\sqrt{\ln(2Q/h)}\ln Q)$ and the second assertion. Padding the resulting palindrome on both ends by an equal number of zeros multiplies its values by a nonzero scalar, preserving coverage.

Finally, $e^w=e\exp(2Q/\varphi(r))$ is bounded when $\varphi(r)>2Q$. If $r\ge\lceil\log_2p\rceil$, the elementary estimate $r/\varphi(r)\ll\ln\ln(3r)$ and the eventual decrease of $\ln\ln(3u)/u$ give $Q/\varphi(r)=O(\ln\ln Q)$. The extra factor is then at most a fixed power of $\ln Q$. The argument requires no exceptional prime set.
