# Two binary blocks force a binomial at exponential fiber density

Let $P$ be the monic minimal polynomial of a nontorsion unit $\alpha$, let $d=\deg P$, and put $H=\ln M(P)$. Choose a prime $\ell$. Read the powers of $X$ in the quotient by $P$ with coefficients modulo $\ell$ at odd primes, or modulo four at $\ell=2$. Use two disjoint blocks of $d$ consecutive powers starting at zero and $h\ge d$. Let $2^d\kappa_h$ be the largest number of binary words giving any one sum on these $2d$ positions. The first block is a basis, so $0<\kappa_h\le1$.

If $\kappa_h\ge\exp(-d/1000)$, there is a nonzero scalar $c\in\mathbb F_\ell$ and an integer $h-d<m<h+d$ such that

```math
             \deg\gcd(\bar P,X^m-c)>0.90d.                             \tag{1}
```

This holds with arbitrary ramification and includes all gcd multiplicities. For $\ell=2$ or $3$ and $d\le h\le Cd$, it gives a fraction at least $2/(5\lceil10(C+1)\rceil)$ of positions with distinct subset sums on the original short prime list whenever $P$ is its marked collision factor. For **two adjacent blocks**, $h=d$, the fraction is **one in fifty**. The input for this conclusion is a count of binary words. The earlier bounded-term criterion allowed general sets of exponents and required a fixed fraction of the maximum possible fiber. [Binary endpoint counts in a polynomial quotient](a-large-binary-fiber-detects-a-sparse-gcd-at-every-prime.md)

## A large fiber gives a small matrix rank

Work in the power basis of $\mathbb F_\ell[X]/\bar P$ and let $A$ represent multiplication by $X$. It is invertible since $P(0)$ is a unit. For $h\in\mathbb Z$ set

```math
 k(h)=\min_M\mathop{\mathrm{rank}}(A^h-M),
```

where $M$ ranges over monomial matrices over $\mathbb F_\ell$. They have exactly one nonzero entry in each row and column. For $h\ge d$ we claim

```math
             k(h)\le \frac{12\ln(1/\kappa_h)}{\ln(4/3)}.             \tag{2}
```

Let $t$ be the largest number of common rows on which $A^h$ has two disjoint sets of $t$ columns each giving an invertible minor. Outside the common rows, subtract linear combinations of them separately to eliminate the first and the second sets of pivot columns. If residuals in that row have nonzero entries on distinct respective columns outside the two sets, both minors extend using the new row. Thus at least one residual has at most one nonzero entry outside the $2t$ pivot columns. Keeping that residual there and putting zeros elsewhere yields a matrix $E$ with at most one nonzero entry per row, and $`\mathop{\mathrm{rank}}(A^h-E)\le3t`$. The corrections lie in the span of the $t$ chosen rows or on the $2t$ chosen columns. At least $d-3t$ columns of $E$ are occupied by invertibility. Retain one row per occupied column and change the other rows to complete a monomial matrix. This gives $k(h)\le6t$.

For a fixed endpoint, a choice of the second block determines at most one admissible first block. On the $t$ selected coordinates the second block then takes at most $2^t$ allowable values. Both selected minors are invertible in the actual coefficient ring, including modulo four at two. The collision probability of the second block projected to these rows is at most $(3/8)^t$. In the normalized Fourier sum, discard all factors except those of the two invertible column sets and apply Cauchy–Schwarz to the squared Fourier factors of the two blocks. Each transpose permutes the characters. The resulting single-digit fourth moment is the collision probability of the sum of two fair bits, namely $3/8$ since $0,1,2$ are different residues. Cauchy–Schwarz on the allowable outputs gives $\kappa_h\le(3/4)^{t/2}$ and proves (2).

## A low-rank approximation forces one large binomial gcd

Let $h\ge d$, $k=k(h)$ and write $Me_i=c_i e_{\pi(i)}$ for a minimizing matrix, indexing from zero. Assign index $i$ the label $(\pi(i)-i,c_i)$. For $1\le j<d$,

```math
        \mathop{\mathrm{rank}}(A^jM-MA^j)\le2k
```

since $A^j$ commutes with $A^h$. At indices with $i+j<d$ and $\pi(i)+j<d$, its column is $c_i e_{\pi(i)+j}-c_{i+j}e_{\pi(i+j)}$. This vanishes exactly for equal labels at $i$ and $i+j$. Its nonzero columns form a graph on coordinate indices of degree at most two, since neither endpoint can occur more than once in each of the two roles. A nonzero loop gives rank one. In each path the columns are independent by deletion of end vertices. In each longer cycle, deleting one edge leaves an independent path. Thus at most $4k$ of the indicated pairs have unequal labels. There are at most $j$ further possible first indices with $\pi(i)+j\ge d$. [Commutator argument for two power bases](../../research/lehmer-mahler-measure/why-two-adjacent-power-bases-exceed-three-to-the-degree.md#multiplication-by-a-separated-power)

Partition into $N=\lfloor d/L\rfloor$ disjoint full intervals of length $L$, where $1\le L\le d$, and discard the remainder. The number of unordered unequal-label pairs within these intervals at lag $j<L$ is at most $4k+j$. Some interval therefore has a label occupying all but at most

```math
                E_0=\frac{(L-1)(8k+L)}{NL}                           \tag{3}
```

sites. Indeed the total unequal-pair count is at most $4k(L-1)+L(L-1)/2$. Within an interval of $L$ sites whose most popular label occurs $L-E'$ times, the unequal-pair count is at least $LE'/2$, by summing squares of the different label counts.

Write $(v,c)$ for this label and put $g=\deg\gcd(\bar P,X^{h-v}-c)$. On its sites the error columns are the corresponding powers times the fixed element $X^h-cX^v$, allowing negative $v$ since $X$ is a unit. They span dimension at most $k$. The translates by all $L$ consecutive powers have rank $\min(L,d-g)$. Indeed their common factor has annihilator generated by $\bar P/\gcd(\bar P,X^{h-v}-c)$ in the polynomial ring; shifting the interval multiplies all columns by a unit. Adding the missing columns gives

```math
                   k+E_0\lt L \quad\Longrightarrow\quad g\ge d-k-E_0.  \tag{4}
```

In (4) one may use $\lfloor E_0\rfloor$ throughout.

If $k=0$, the first column already gives $g=d$. Otherwise (2) at the stated threshold gives $k/d\le12/(1000\ln(4/3))<0.042$, so $d\ge24$. Set $L=\lfloor d/8\rfloor$ and $N\ge8$. Then $E_0<k+d/64$. For $k=1$ and $24\le d<48$, $L\ge3$ and $\lfloor E_0\rfloor\le1$, giving $g\ge d-2>0.90d$. For $d\ge48$, $k+E_0<2k+d/64<0.10d<L$ since $L\ge(d-7)/8$. Equation (4) proves (1).

In fact if $k=o(d)$ and $k\ge1$, take $L=2k+1$. Then $E_0=O(k^2/d)$ and (4) gives $g\ge d-k-O(k^2/d)$. In particular a relative fiber of size $\exp(-o(d))$ forces a single binomial gcd of degree $d-o(d)$.

## The original fraction and a test at arbitrarily late starts

For $\ell=2$ or $3$, the scalar in (1) satisfies $c^{\ell-1}=1$. Set $b=(\ell-1)(h-v)$, so $\deg\gcd(\bar P,X^b-1)>0.90d$ and $b\le(\ell-1)(C+1)d$ for $h\le Cd$. Let $J\ge2$. Multiplication by $1-X^{bi}$ on the integral power basis has nullity at least $0.90d$ modulo $\ell$ for each $1\le i<J$, and its determinant is nonzero because $\alpha$ is nontorsion. Thus its norm is divisible by $\ell$ to at least that nullity. Take the product of these elements with multiplicities $J-i$. On the unit circle the polynomial $V_J(Z)=\prod_{i=1}^{J-1}(1-Z^i)^{J-i}$ has modulus at most $J^{J/2}$ by the Vandermonde determinant. Its degree is $J(J^2-1)/6$. The maximum modulus principle inside and outside the circle bounds the same norm from above, giving

```math
           H\ge\frac{3d}{b(J+1)}
               \left(0.90\ln\ell-\frac{\ln J}{J-1}\right).
```

Use $J=6$ at two and $J=3$ at three. In either case $H>\ln(3)/(10(C+1))$. The all-width extraction estimate for amplification parameter $\lceil10(C+1)\rceil$ gives the announced fraction, including on the finite prime list through exact transfer of the signed equalities at its marked factor. [All-width extraction on the original positions](a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

At a **single** prime $\ell$, take any observed starts $h_i\ge d$ and integer coefficients $n_i$ with

```math
 d\le h=\left|\sum_i n_i h_i\right|\le Cd,\qquad
                \sum_i |n_i|\ln(1/\kappa_{h_i})\le d/1000.            \tag{5}
```

Then (1) holds at this effective $h$. The rank distance satisfies $k(-s)=k(s)$ and $k(s+t)\le k(s)+k(t)$ because products and inverses preserve the group of monomial matrices and multiplication by an invertible matrix preserves rank. Apply (2) to the observed starts and (3)–(4) at $h$. The positions of the observed blocks can be arbitrarily late. At two or three their contribution to the original fraction depends only on $C$. For example two starts with difference $d$ and $\kappa_{h_1}\kappa_{h_2}\ge e^{-d/1000}$ suffice.

Consequently, if the largest dissociated fraction on the original list is less than $2/(5\lceil10(C+1)\rceil)$, **every** start $d\le h\le Cd$ at both of these primes has fewer than $2^d e^{-d/1000}$ words at each endpoint. For any late starts at one of these primes whose integer combination lies in this interval, the product $\prod_i\kappa_{h_i}^{|n_i|}$ is strictly smaller than $e^{-d/1000}$.

In particular let $\theta$ be the proportion of starts with $\kappa_h\ge e^{-d/2000}$ in one period of multiplication by $X$ in the quotient modulo three or four. Every period has a start with $\kappa_h=1$, since a multiple of the period repeats the first basis, so $\theta>0$. Take $C=1/\theta$. Some interval of $\lfloor Cd\rfloor+1$ consecutive late starts contains more than $d$ qualifying starts, by averaging over the period. Its first and last qualifying starts differ by a value in $[d,Cd]$. Equation (5) now gives the unconditional bounds

```math
  H>\frac{\theta\ln3}{10(1+\theta)},\qquad
  \frac{D_a}{a}\ge\frac{2}{5\lceil 10(1+1/\theta)\rceil},
```

where $D_a$ is the largest dissociated selection on the original list with marked factor $P$. This uses only a frequency of binary endpoint counts in a finite quotient. A uniform lower bound on that frequency in the remaining cases is open.

## Adjacent blocks with an exponentially small relative fiber

Take $q=1427$, $D=q-1$, $s=q^j$ and $d=Ds$ for integers $j\ge0$. Use the signed reciprocal polynomial $P=P_0(X^s)$ where $P_0=X^D-\sum_{i=1}^{D-1}X^i+1$. It reduces modulo two to $\Phi_{q^{j+1}}$, irreducible there since two has order $Dq^j$ modulo $q^{j+1}$. To check the order, $q$ is prime, $D=2\cdot23\cdot31$, and $2^{D/r}$ modulo $q$ for $r=2,23,31$ gives $1426,965,489$ respectively. Also $2^D\equiv14271=1+10q\bmod q^2$, which gives the order at each higher power by the binomial theorem. Thus $P$ is irreducible, and $P(1)<0$ gives a real root above one.

For **adjacent blocks** at three, the exact relative maximum is

```math
                      \kappa_d=\left(\frac{1+2^{1-D}}3\right)^s .
```

Indeed, put $Q=1+X+\cdots+X^{D-1}$. Modulo three $P_0=(X+1)Q$, so in the quotient $XQ=-Q$ and $X^D-1=(X-1)Q=Q$. Multiplication by $X^D$ sends the second block $Y$ to $Y+QY(-1)$. For fixed $\lambda=Y(-1)$ and target $z$, both choices of the bit $Y_i$ are allowed precisely where $z_i=\lambda+1$, and all other bits are prescribed. On $n$ free bits a signed sum modulo three hits a prescribed residue in at most $(2^n+2)/3$ ways by the three-character filter, since $|1+\exp(2\pi i/3)|=1$. If $z$ is nonconstant and $n_r$ counts entries equal to $r$, then $\sum_r2^{n_r}\le2^{D-1}+3$. The three choices of $\lambda$ give at most $(2^{D-1}+9)/3$ words.

For constant $z$, the free case has all $D$ bits. Half of their coefficients in $Y(-1)$ are positive, half negative. The character filter gives $(2^D+2)/3$ solutions for $\lambda=0$ and $(2^D-1)/3$ for each nonzero $\lambda$. The two prescribed cases give all zeros or all ones, both evaluating to zero at $-1$. Thus each constant target has exactly $(2^D+2)/3$ words, the maximum. Substitution of $X^s$ separates the coefficient positions into $s$ independent residue classes modulo $s$, proving the formula. This fraction tends to zero and stays above $e^{-d/1000}$ since $\ln3<D/1000$. Every fixed member supplies an actual signed collision at its sufficiently large eligible reducing primes. [Realizing signed polynomials at eligible primes](which-gcd-cases-give-a-uniform-fraction-of-the-original-positions.md#signed-collisions-with-both-gcds-zero)

For an example with **shifted blocks** at two, the signed irreducible family $B(X^s)$ in the same reference has $s=11^j$, $d=10s$, and reduces to $\Phi_{11s}$ modulo two. Then $X^{11s}=1+2u$ modulo $(4,P)$ and $X^{22s}=1$ there by squaring. At $h=22s$ the two blocks coincide in the quotient, and the endpoint with every power-basis coordinate equal to one has exactly $2^d$ binary representations.

It remains open whether every possible failure of the conjectured uniform fraction is ruled out by a binary count of this kind or by another positive criterion.
