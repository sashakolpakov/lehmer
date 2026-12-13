# What one ordinary doubling reveals about the rank of local binary returns

Write $Y_k(x)$ for the number of binary subset sums on $1,x,\ldots,x^{k-1}$ at a nonzero element of a prime field. A signed return is a difference of two binary words with the same endpoint. Let $G_W$ be the monic rational gcd of all nonzero signed returns on $W$ sites when such a return exists. Removing their initial monomials gives the same gcd, since the trimmed words are themselves returns. The polynomial is integral and has unit constant term.

Take $j\ge2$, $W=jm$, $d=\deg G_W$ and $1\le d\le m$. Put $s=\ln Y_m(x)$ and $q=\lfloor m/d\rfloor$. At every prime,

$$
 \frac{Y_{jm}(x)}{Y_m(x)}
 \ \ge\
 \left[1+(j-1)\max\left\{\frac12,\exp\left(-\frac{s}{dq}\right)\right\}\right]^d. \tag{1}
$$

In particular, if $s=o(m)$, then

$$
 \ln\frac{Y_{2m}(x)}{Y_m(x)}
 \ \ge\ (\ln2-o(1))\deg G_{2m}.                                      \tag{2}
$$

Indeed, the injective prefix before the first collision has at most $s/\ln2$ sites, so $d\le s/\ln2=o(m)$ and $dq\sim m$. The case $d=0$ follows by monotonicity. The estimate applies to the entire gcd, including multiplicities, even when it fails to vanish at $x$. It improves the factor $\ln(3/2)$ in the degree estimate from a measured doubling when $s=o(m)$. In unrestricted order the coefficient $\ln2$ is optimal already at $x=1$. If $p>2m$ then $G_{2m}=T-1$, $Y_m=m+1$ and $Y_{2m}=2m+1$. [Earlier degree and marked-factor bounds](../2026-12-09/what-one-slow-doubling-determines-about-all-binary-collisions.md)

Sharpness also occurs in growing dimensions. For $d$ a power of two let $\zeta$ be a primitive $2d$th root of unity. Fix $m=kd$ with $k\ge2$. In each of the $d$ residue classes of exponents the powers alternate in sign along one basis direction. Thus $Y_m(\zeta)=(k+1)^d$ and $Y_{2m}(\zeta)=(2k+1)^d$. To realize this at a prime, choose an even integer divisible by all primes up to $(2m)^d$ and take any prime divisor $p$ of its $d$th power plus one. Its residue $x$ has order $2d$. Every width-$2m$ signed word nonzero at $\zeta$ has nonzero integer norm of absolute value at most $(2m)^d<p$, preserving every distinction at $x$. The signed return $T^d+1$ itself occurs, giving $G_{2m}=T^d+1$. Sending $k,d\to\infty$ gives the coefficient in (2). These examples have order below the binary width.

## Reserving a cube while keeping the other endpoints

Lift each site to $(x^i,[T^i])$ in $\mathbb F_p\times\mathbb Q[T]/(G_W)$. Projection to the first coordinate preserves exactly the partition of the binary words across all $W$ sites. Every $d$ consecutive columns have linearly independent second coordinates since $T$ is invertible modulo $G_W$. Their binary sums form a cube $C$ on a basis of a free subgroup.

For any such cube and finite nonempty input sets $U,V$ in the ambient group,

$$
               |U+V+C|^{1/d}\ge |U|^{1/d}+|V|^{1/d}.                   \tag{3}
$$

On one pair of cosets of the cube subgroup, identify coordinates with $\mathbb Z^d$ and thicken the two inputs by the unit half-open cube. The sum of the thickenings lies in the output thickened by the same unit cube, giving the bound by Brunn–Minkowski. For several cosets, let $u,v$ be the largest slice sizes of $U,V$. Adding a largest $V$-slice to every occupied $U$-slice gives distinct output cosets and at least $|U|(1+(v/u)^{1/d})^d$ points. The analogous bound with the sets exchanged gives (3), according to which of $v/u$ and $|V|/|U|$ is larger. [Discrete cube inequality, equation (4)](../../solved-conjectures/research/lehmer-mahler-measure/bounded-binary-doubling-recovers-every-native-quinary-relation.md#the-degree-cost-of-doubling)

In one $m$-site block choose $q$ disjoint intervals $I_i$ of length $d$. Pick a uniform endpoint and its lexicographically least representing word $B$. Every restriction of $B$ is lexicographically least for its own subtotal on its retained sites. A smaller representative there would lower the full word. Write $A_{-i}$ for the support after removing $I_i$. Applying the entropy chain rule to the restrictions and using that each site occurs at least $q-1$ times gives

$$
  \sum_{i=1}^q \ln |A_{-i}|
  \ \ge\ \sum_{i=1}^q H(B_{-i})
  \ \ge\ (q-1)H(B)=(q-1)s .
$$

Some interval therefore leaves $|A_{-i}|\ge e^{s-s/q}$. Every interval also leaves at least $e^s/2^d$ endpoints. Start with the full first block. For each subsequent block retain the indicated interval as the cube in (3), using its remaining positions as $V$. Each step adds at least $e^{s/d}\max\{1/2,e^{-s/(qd)}\}$ to the $d$th root of the accumulated size. This proves (1).

## How many independent equalities already fit in shorter intervals

Suppose the first nonzero signed return has degree $a<n$, after trimming. For $a+1\le w\le n$ let $r_{n,w}$ be the rational codimension in $\mathbb Q^n$ of the span of **all actual returns supported in an interval of at most $w$ sites**. For every $a\le k\le w$,

$$
     r_{n,w}\ln(1+\lfloor k/a\rfloor)\le \ln Y_k(x).                    \tag{4}
$$

To see this, take the quotient by that span. All fitting shifts of the first monic relation lie in the span. Its constant term is a unit, so the recurrence expresses every column in terms of any $a$ consecutive columns, both forwards and backwards. Each such interval contains a basis of the quotient. Lift the columns to the product of the prime field and the quotient. On any $k$-site interval every binary equality persists in the lift. Use $\lfloor k/a\rfloor$ disjoint bases there. For positive $r_{n,w}$ the first cube has size $2^{r_{n,w}}$. Each subsequent cube increases the $r_{n,w}$th root of the size by at least one, by (3) with a singleton as $V$. This gives (4), with rank zero immediate.

If $n\ge w+a-1$, the quotient has exactly $r_{n,w}=\deg G_w$ dimensions. Modulo the first relation of degree $a$, the remainders of the short returns generate the ideal of $G_w$. Shifts through $a-1$ suffice to generate that ideal as a rational vector space, since every multiplier has a representative of degree below $a$. All these shifts fit in $n$ sites. The fitting shifts of the first relation span its kernel of reduction, proving the equality in the original window.

For $s_n=\ln Y_n=o(n)$, taking $w=k=n$ and $a\le s_n/\ln2$ in (4) gives $r_{n,n}\le(1+o(1))s_n/\ln(n/s_n)$. The local conclusion is stronger at a sequence attaining the sharp growth floor. Take $n=\lceil\log_2p\rceil$, $\operatorname{ord}_p(x)>2n^2$, and $s_n=(A+o(1))n/f$ in either of the following regimes:

- $f=1/L(n)\to\infty$ and $A=1$, where $L(n)$ is the minimum positive logarithmic Mahler measure among algebraic units of degree at most $n$.
- $f=(\ln n/\ln\ln n)^3$ and $A$ is the finite lower limit of $f(d)\ln M(\alpha)$ over nontorsion units of degree $d\to\infty$, with $f(d)=(\ln d/\ln\ln d)^3$ in this expression.

For any fixed $0<\theta<1$ choose $w=\lfloor n/f^\theta\rfloor$. The cancellation estimate at extremizers gives $\ln Y_w=o(n/f)$ for every $w=o(n)$. Also $a=O(n/f)$ and $\ln(1+\lfloor w/a\rfloor)\ge(1-\theta)\ln f-O_A(1)$. Thus at the same prime there exist

$$
                  n-o\left(\frac{n}{f\ln f}\right)                     \tag{5}
$$

linearly independent signed returns, each supported in a single interval of length at most $w$. Their full local span is the space of fitting multiples of $G_w$. The codimension measures all rational linear statistics of the binary digits that these local replacements preserve. [Cancellation bound at an extremal prime, equation (8)](what-cancelling-shared-binary-blocks-forces-at-the-original-width.md#a-short-free-prefix-at-every-extremal-prime)

There is also a restriction on the factors seen at macroscopic widths. For every fixed $\eta>0$ and $(1/2+\eta)n\le w\le n$, the gcd $G_w$ has at most one noncyclotomic irreducible factor counted with multiplicity on such a sequence. The largest-atom estimate modulo any monic unit polynomial gives $\ln Y_w\ge wI(\ln M(G_w))$, where $I$ is increasing, positive on positive arguments and $I(t)/t\to1$ as $t\downarrow0$. Thus $\ln M(G_w)\le(A+o(1))n/(wf)$. Each noncyclotomic factor has degree below $n$ and logarithmic measure at least $(A-o(1))/f$ by the corresponding degree bound. Two factors would exceed the available measure. This count also allows a gcd consisting entirely of cyclotomic factors or the constant one. [Largest-atom estimate for a full polynomial](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)
