# A short balanced collision from the large-digit count at one prime

Let $p$ be prime, let $x$ be a nonzero residue of multiplicative order greater than $\sqrt{8p}$, and put $n=\lceil\log_2 p\rceil$. Write $S_a$ for the ordinary subset sums of $1,x,\ldots,x^{a-1}$. Put $v=\lfloor\sqrt n\rfloor$, $Q=2^v$, $E=10^{100}$, $Y=|S_n|$, and $Z=|Q S_{n+v}|$. The last expression counts residues represented with digits from zero through $Q$. Assume the single numerical condition

~~~math
             2^{(E-1)n}\lt Y^{100E}\le Z^{100E}<2^{(E+1)n}.               \tag{1}
~~~

Every such input has $n>10^{208}$. On every input there is a monic irreducible integer polynomial $P$ with $P(x)=0\pmod p$. Its degree $d$ satisfies

~~~math
              Q^dY\le Z,\qquad d<\frac{n}{50Ev}.                        \tag{2}
~~~

Let $L=\lceil40d\ln(2d)\rceil$ and $j=\lfloor L/2\rfloor$. Two distinct $j$-subsets among the first $L$ powers have the same sum modulo $p$. The degree is recoverable from finite data before that search. In particular the collision arity is $O(\sqrt n\ln n)$, improving the previous bound proportional to $n$. The constants in (2) are independent of the prime. [The numerical band and its sufficient collision criterion](how-far-distinct-multiset-sums-can-persist-in-a-slow-prime-cycle.md#a-single-numerical-band-in-the-original-finite-group-suffices)

## Extracting a rational space of relations

For $4\le n\le10^8$, (1) gives $Z<p$, and Cauchy–Davenport gives $Z\ge Q(Y-1)+1>QY/2$, since $Y\ge2$. This implies $v-1<n/(50E)$, which is impossible in this range. For $n\le3$ the order condition already fails. Hence assume $n\ge10^8$. Define

~~~math
     B=\lfloor Q/n\rfloor,\qquad b=\left\lfloor\frac{\ln Z}{\ln(B+1)}\right\rfloor .
~~~

Here $v\ge0.999\sqrt n$, $\log_2 n\le v/10$ and $\log_2(B+1)\ge v-\log_2n$. The last inequality in (1) gives $b\le0.012n/v\le0.013\sqrt n$. For an integer $t$ from $n-b$ through $n$, identify $\mathbb Q^t$ with polynomials of degree less than $t$. Let $V_t$ be the rational span of all integer vectors of coefficient height at most $B$ vanishing at $x$ modulo $p$.

Every integer vector in $V_t$ vanishes at $x$ modulo $p$. Indeed, if one integral vector has nonzero evaluation, its integer multiples represent all $p$ residues. Choose a basis of $V_t$ among its short modular relations. Express each representative in this basis and subtract the nearest integer multiple of each basis vector. The resulting representative still has integral coordinates, and each has absolute value at most $tB/2$. One common translation of these vectors places all their coordinates in $[0,Q]$, since $tB\le Q$. Their evaluations would give $p$ values in $QS_t$, contrary to $|QS_t|\le Z<p$.

Let $k_t$ be the codimension of $V_t$. The constant vector $1$ gives $k_t\ge1$. Choose $k_t$ coordinate vectors independent in the quotient. All digit vectors in $`\{0,\ldots,B\}`$ on those sites evaluate distinctly modulo $p$, since the difference in any collision would belong to $V_t$. Thus $(B+1)^{k_t}\le Z$ and $k_t\le b$.

Both $V_t$ and $TV_t$ lie in $V_{t+1}$. Since $t>b$, $V_t$ is nonzero. Multiplication by $T$ increases the maximum degree in any nonzero finite-dimensional polynomial space, so $\dim(V_t+TV_t)\ge\dim V_t+1$. Consequently $k_{t+1}\le k_t$. At two successive widths the codimension is equal, because there are $b+1$ widths and at most $b$ positive values. At the smaller width $t$ one has $\dim(V_t+TV_t)=\dim V_t+1$.

For any nonzero rational polynomial space $V$ of dimension $s$ satisfying $\dim(V+TV)=s+1$, there is a polynomial $D$ with $V=D\mathbb Q[T]_{<s}$. For $s=1$ choose a generator. For $s>1$ the subspace $`U=\{f\in V:Tf\in V\}`$ has dimension $s-1$, since $TU=TV\cap V$. Now $U+TU\subset V$ has dimension at least $s$, so it equals $V$ and induction applies to $U$. Choose the generator $D$ of $V_t$ primitive and integral. Then $\deg D\le k_t\le b$, and the saturation proved above gives $D(x)=0\pmod p$.

## Marking one nontorsion unit

The $2^t$ binary words have at most $Y<2^t$ possible residues, since $t\ge n-b>0.999n$. Thus $D$ divides a nonzero signed difference of two binary words over $\mathbb Q[T]$. On removing its initial monomial, this difference has leading and constant coefficients of absolute value one. Every irreducible primitive factor other than $T$ can therefore be taken monic with constant term $\pm1$. Since $D$ is primitive and $x\ne0$, choose such a factor $P$ satisfying $P(x)=0\pmod p$. Set $d=\deg P$, choose a complex root $\alpha$, and put $H=\ln M(P)$, where $M$ is the Mahler measure.

The factor $P$ is noncyclotomic. Otherwise, for its conductor $m$ one has $`\mathop{\mathrm{ord}}_p(x)\mid m`$ and $m\le2\varphi(m)^2=2d^2$. The totient inequality follows by multiplying the prime power factors of $\varphi(m)^2/m$, each at least one except the factor $1/2$ for $2^1$. Here $2d^2\le2b^2<\sqrt{8p}$, contradicting the assumed order.

The native binary words evaluated at $\alpha$ and their reductions at $x$ have exactly the same equality partition at width $t$. A modular equality has signed difference in $V_t$, hence divisible by $D$ and $P$. A native equality reduces modulo $p$ because $P(x)=0$. Denote the common count by $Y_t$. The native binary maximum-atom estimate yields

~~~math
        \frac{1-e^{-2H}}2\le\frac{\ln Y_t}{t}
             \le\frac{(1+1/E)n\ln2}{100t},\qquad H<0.0071.             \tag{3}
~~~

Indeed the lower estimate follows from the determinant bound with $\rho_K\ge e^{2H}$ and $\psi(b)\ge b^2/2$. Jensen's formula and the geometric mean bound on the $L^2$ norm give $\rho_K\ge e^{2H}$ by the monic polynomial minimization formula there. [Native determinant and support bounds](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md)

Now every modular relation of width up to $n+v$ and height up to $2Q$ vanishes at $\alpha$. If $W(\alpha)\ne0$, its nonzero integral norm would be divisible by $p$ because $P$ and $W$ have the common root $x$ modulo $p$. The upper bound is

~~~math
       \ln |N(W(\alpha))|\le d\ln(2Q(n+v))+(n+v)H<\ln p.              \tag{4}
~~~

Indeed $d\le0.012n/v$, $\ln(2Q(n+v))<0.8v$, $n+v<1.001n$, and $\ln p>(n-1)\ln2$ for the present range. This proves (4) and the equality of the native and modular partitions with digits up to $2Q$. Also $`\|P\|_1\le2^d e^H<B`$ by expanding the product over roots, so $P$ itself lies in $V_t$. Hence $D$ equals $P$ up to sign. In particular one can recover $P$ by enumerating monic modular relations of degree at most $b$ and height at most $B$ and taking the unique one of least degree.

## Measuring the degree and excluding an initial range

Since $d\le b<v$, use the first $d$ sites with digits $0,\ldots,Q-1$ and the next $n$ with digits zero and $Q$. In the native ring $\mathbb Z[\alpha]$, the first sites give $Q^d$ distinct classes modulo $Q$ by the power basis. At each choice of those sites the remaining terms give $Y$ different endpoints, by (4) and injectivity of multiplication by $Q\alpha^d$. All the words fit within $n+v$ and their reductions preserve every distinction. This gives $Q^dY\le Z$. Taking the difference of the two outer exponents in (1) proves (2).

One may also read $d$ from ordinary sumsets. For $q=Q,2Q$, the native zonotope bound puts $|qS_n|$ between $`(q-2\lceil\|P\|_1/2\rceil-1)^d V`$ and $(q+1)^d V$, where $V$ is the volume of the same power-column zonotope in the integral power basis for both values of $q$. By (4) these are the modular counts. Because $d\le0.013\sqrt n$ and $`\|P\|_1\le2^d e^{0.0071}`$, the error in $\ln |qS_n|-d\ln q-\ln V$ tends uniformly to zero. Hence for sufficiently large $n$, rounding $\log_2(|2QS_n|/|QS_n|)$ recovers $d$. [Proof of the integer zonotope bounds](a-degree-and-count-bound-from-adding-the-ordinary-subset-sums-to-themselves.md#recovering-the-exact-degree-from-two-larger-sumsets-at-one-prime)

For $10^8\le n\le10^{208}$, $n/v<\sqrt n+2$ and (2) gives $d\le200$. A nontorsion algebraic unit has degree at least two. Voutier's explicit bound gives $H>2/(\ln(3d))^3\ge2/(\ln 600)^3>0.0075$, contradicting (3). Thus (1) has no inputs through the asserted cutoff. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

## Finding a balanced collision

At width $L$ the number of algebraic binary endpoints is at most $(6L)^d e^{LH}$. To see this, use one real coordinate at each real embedding and both real and imaginary coordinates at one embedding per complex pair. Each coordinate has absolute value at most $L\max(1,|\alpha_i|)^{L-1}$. Partition each axis into intervals of length $1/2$, taken half open. Distinct algebraic integers cannot share a cell because every real or complex conjugate of their difference would have modulus strictly less than one. Multiplying the numbers of intervals gives the stated bound.

There are at least $2^L/(L+1)$ binary words of weight $j=\lfloor L/2\rfloor$. With $L=\lceil40d\ln(2d)\rceil$ one has $\ln(6L)\le12\ln(2d)$ and $\ln(L+1)\le L/4$. Hence $L\ln2-\ln(L+1)> d\ln(6L)+LH$ by (3). Enumerate the $j$-subsets of the first $L$ powers, recording the residue of each sum until two agree. The embedding estimate proves this search succeeds, with two distinct subsets, even in the native ring. Because $j=O(\sqrt n\ln n)=o(n)$ and $p>2^{n-1}$, the window $\lfloor(j/32)(128p)^{1/(2j)}\rfloor$ of the sufficient condition contains all $L$ sites for sufficiently large $n$.

## Choosing a stronger digit test

For each prescribed integer allowance $F(n)\to\infty$ one can choose a different sufficient test whose guaranteed collision arity is eventually at most $F(n)$. In (1) replace $v$ by $\lfloor n/h(n)\rfloor$, where $h(n)=\min(n^{1/3},\sqrt{F(n)})$, and again put $Q=2^v$. The earlier transfer proof applies because $v+\ln Q=o(n)$. Here $v\ge\lfloor\sqrt n\rfloor$ eventually. The extraction above still gives $b\le0.012n/v$, (3), and (4) for all sufficiently large $n$, since $v=o(n)$. In particular $d<n/(50Ev)=O(h(n))$, so the arity is $O(h(n)\ln(2h(n)))=o(F(n))$. The choice of the digit test depends on $F$ and precedes taking the large-prime limit. A single fixed arity valid on a sufficient test remains open. [Transfer with prescribed sublinear digit and site budgets](how-far-distinct-multiset-sums-can-persist-in-a-slow-prime-cycle.md#a-single-numerical-band-in-the-original-finite-group-suffices)
