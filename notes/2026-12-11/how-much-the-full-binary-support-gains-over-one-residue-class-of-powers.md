# How much the full binary support gains over one residue class of powers

Write $S_n(z)$ for the ordinary subset sums of $1,z,\ldots,z^{n-1}$ and $K_n(z)=|S_n(z)|$. For an algebraic number $\alpha$ of degree $d$, a stride $q$ with $2(q-1)<d$, and $k=\lfloor n/q\rfloor\ge1$, put $M=K_k(\alpha^q)$. There is an absolute constant $c>0$ such that

```math
 K_n(\alpha)\ge c\min\{M^2,\,5^{q/2}M\}. \tag{1}
```

The first $kq$ sites provide the full rectangle of exponents $qi+j$, for $0\le i<k$ and $0\le j<q$. In particular (1) counts original binary outputs. Each of the different directions used in the proof can use this same rectangle.

## Projections encoded by binary columns

Let $A=S_k(\alpha^q)$. At column $j$ choose one of the five coefficient pairs $(0,0),(1,0),(-1,0),(0,1),(0,-1)$. Let $U,V$ be the two resulting integer polynomials. A translate of $U(\alpha)A+V(\alpha)A$ lies in $S_n(\alpha)$. In a positive column copy the binary digits of the corresponding element of $A$. In a negative column copy their complements, which adds the fixed sum of all powers in that column to the signed contribution. Disjoint columns can use different copies of the same digits.

Let $D$ count the distinct projective directions $[U(\alpha):V(\alpha)]$ with at least one nonzero entry. Each of these projects the $M^2$ points of $A\times A$ onto at most $K=K_n(\alpha)$ values. Thus

```math
 K\gg\min\{M^2,M\sqrt D\}. \tag{2}
```

Indeed suppose $t=M^2/(2K)$ exceeds a sufficiently large absolute constant. For each direction, lines with at least $t$ grid points account for at least $M^2/2$ incidences. At richness $j\ge2$ the complex Szemerédi–Trotter theorem bounds the number of such lines by $O(M^4/j^3+M^2/j)$. No line meets the grid in more than $M$ points, so the first term dominates. Summing incidences over dyadic levels from $t$ up gives $O(M^4/t^2)$. Lines belonging to distinct projection directions are distinct, whence $D M^2\ll M^4/t^2$. For bounded $t$ the other branch of (2) applies. [Tóth, The Szemerédi–Trotter theorem in the complex plane](https://arxiv.org/abs/math/0305283)

## Counting directions without overcounting common factors

At least an absolute positive fraction of the $5^q$ signed pairs $U,V$ have coprime reductions modulo two. To see this, take independent uniform columns. Given a monic irreducible $R$ of degree $j\le q$, condition on the coefficients from index $j$ upward. The lower $j$ coefficient pairs are specified if $R$ divides both polynomials, so this event has probability at most $(2/5)^j$. Summing over irreducibles of degree at least $J$ through $q$ costs at most $\sum_{j\ge J}(4/5)^j$. Exclude an identically zero pair by requiring a nonzero constant column, which has probability $4/5$ and excludes a common factor $T$.

For the finitely many irreducibles $R\ne T$ of degrees below $J$, write $E=\mathbb F_2[T]/\prod R$. Conditional on the constant column, the reductions of $(U,V)$ approach the uniform distribution on $E^2$ as $q$ increases. Indeed, every block of $\dim E$ consecutive positive powers of $T$ forms a basis of $E$ since $T$ is invertible. Every nontrivial additive character is nontrivial on some digit in every such block. Its Fourier coefficient for that digit has absolute value at most $3/5$, as the three possible support pairs have probabilities $1/5,2/5,2/5$. Block independence gives convergence to uniform. The Chinese remainder theorem gives limiting conditional probability $\prod_R(1-4^{-\deg R})$ of avoiding these common factors. That product is at least $1/2$ by the Euler product over monic polynomials in $\mathbb F_2[T]$ at $1/4$. Choose $J$ once so that the preceding tail costs less than $1/5$. The finitely many smaller $q$ have positive success probability.

For each successful pair the two integer polynomials have no common nonconstant factor over $\mathbb Q$. Each nonzero one has leading coefficient $\pm1$, so a common monic integer factor would retain its degree modulo two. Two such pairs determine the same formal projective direction only if they agree up to an overall sign. A nonzero determinant $UV'-U'V$ has degree at most $2(q-1)<d$, so distinct formal directions remain distinct at $\alpha$. This proves $D\gg5^q$ and hence (1).

## Comparison at high-order prime multipliers

Put $n=\lfloor\log_2p\rfloor$. There is a single relative-density-one set of primes on which the following holds along every sequence with $`\mathop{\mathrm{ord}}_p(y)>2n^2`$ and $h=(\ln K_n(y))/n\to0$. For any sequence of positive integer strides with $q\to\infty$ and $qh$ bounded,

```math
 \ln K_n(y)\ge \ln K_{\lceil n/q\rceil}(y^q)+\tfrac q2\ln5-O(1)
 \ge \frac1q\ln K_n(y^q)+\tfrac q2\ln5-O(1). \tag{3}
```

Indeed the exact small-support comparison at width $\lceil\log_2p\rceil$, with any one fixed sufficiently small exponent, supplies a nontorsion algebraic unit $\alpha$ reducing to $y$ that preserves every binary equality through width $n$. The extra digit between the two widths increases the support by at most a factor two. Thus each sublist inside the rectangle has the same native and modular support cardinality. For $H=\ln M(\alpha)$ the native entropy estimate gives $H\ll h$ for small $h$. Dobrowolski's bound implies that $d=\deg\alpha$ grows faster than every fixed power of $1/h$, since $H\gg(\ln\ln d/\ln d)^3$ for unbounded $d$. Also $d\le n$ for all sufficiently late terms, since $K_n(\alpha)=e^{o(n)}$ implies a nontrivial signed return of degree below $n$. [Exact small-support comparison and native entropy bound](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md) · [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

In particular $d/q^2\to\infty$. Since $[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]\le q$, at least $\min(k,\lceil d/q\rceil)$ initial powers of $\alpha^q$ are linearly independent over $\mathbb Q$. Thus $M\ge5^{q/2}$ eventually. The second factor in (1) then applies. Passing from $k$ to $\lceil n/q\rceil$ costs at most a factor two. Partitioning the $n$ sites of the powered list into at most $q$ translates of blocks of length $\lceil n/q\rceil$ gives the second inequality of (3). The same proof works for any $q$ with $q^2=o(d)$. The additive gain has order $q$ and leaves open a positive lower bound independent of $p$ for $h$.

