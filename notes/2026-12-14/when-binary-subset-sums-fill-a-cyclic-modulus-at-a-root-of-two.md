# When binary subset sums fill a cyclic modulus at a root of two

Let $q\ge3$ be odd and $x^m=2\pmod q$. Write $S_t(x)$ for the subset sums of the first $t$ powers of $x$ in $\mathbb Z/q\mathbb Z$. Suppose $F(T)=\sum_{k=0}^d f_k T^k$ is a nonzero integer polynomial with $d<m$ and $F(x)=0\pmod q$. Put $B=\sum_k|f_k|$, $b=\lceil\log_2 B\rceil$, and

```math
 s=\#\left\{0\le j\lt m:B+\sum_{k>j}|f_k|>2^b\right\},\qquad U=bm+s .
```

Then $s\le d$ and the ordinary binary words give **every residue** by width $U$. Every shorter prefix satisfies

```math
 S_U(x)=\mathbb Z/q\mathbb Z,\qquad
 |S_t(x)|\ge q^{1/\lceil U/t\rceil}\ge\exp\!\left(\frac{t\ln q}{U+t}\right)
 \qquad(1\le t\le U).                                                   \tag{1}
```

In particular, if $F$ is a signed relation on at most $w$ sites and $m\le C\ln q$, then $|S_t(x)|\ge e^{ct}$ for every $t\le U$, with $c=1/[2C(\lceil\log_2 w\rceil+1)]$. This includes the short prefix $t=\lfloor\log_2\lceil\log_2 q\rceil\rfloor$, since $2^U\ge q$. The statement holds for all the indicated inputs, including composite $q$. For the scalar moduli constructed from a fixed unit polynomial $P$, one may take $F=P$ once $m>\deg P$. The comparison $m\le C\ln q$ would still need a uniform $C$ to give a common exponent in that construction. [Scalar congruence construction](one-odd-cyclic-modulus-preserving-every-binary-equality.md) · [Earlier bounds for moving roots of two](../../research/lehmer-mahler-measure/binary-growth-at-moving-roots-of-two-in-a-prime-cycle.md)

## Representatives with bounded digits

Use the basis $1,T,\ldots,T^{m-1}$ of $\mathbb Z[T]/(T^m-2)$ and let $A$ be the matrix of multiplication by $F$. The polynomial $T^m-2$ is Eisenstein at two, so $A$ is invertible over $\mathbb Q$. Its quotient $\mathbb Z^m/A\mathbb Z^m$ maps onto $\mathbb Z/q\mathbb Z$ by evaluation at $x$. In row $j$ of $A$, the coefficients $f_k$ with $k\le j$ occur once and those with $k>j$ occur doubled, because the powers wrap once across $T^m=2$. Thus the sum of absolute row entries is $D_j=B+\sum_{k>j}|f_k|$.

Fix $0<\epsilon<1$. Every integer coset has a representative in $\epsilon\mathbf1+A[0,1)^m$ by subtracting $A\lfloor A^{-1}(v-\epsilon\mathbf1)\rfloor$ from any representative $v$. Its $`j`$th coordinate is in an interval of length $D_j$ with noninteger endpoints, so there are at most $D_j$ consecutive integer choices. Translating by the same integer vector in all cosets places the coordinate choices in $[0,D_j-1]$ and permutes the cosets.

The $D_j$ are nonincreasing and bounded by $2B$. The last $m-s$ coordinates therefore use at most $b$ binary digits each and the first $s$ at most $b+1$. Bit $k$ of coordinate $j$ is read at the original site $j+km$, since $x^{j+km}=2^k x^j$. The available sites form exactly the prefix of length $U$. This proves full coverage. Splitting that prefix into $\lceil U/t\rceil$ consecutive blocks of length at most $t$ gives the other bounds in (1).

## Fewer digits for a sparse relation

Let $w$ be the number of nonzero coefficients, and write $`\|F\|_2^2=\sum_k f_k^2`$. A second sufficient width for full coverage is $b' m$, where

```math
 D=\left\lfloor\|F\|_2\sqrt{2\ln(2e[w(w-1)+1])}\right\rfloor,
 \qquad b'=\lceil\log_2(2D+1)\rceil .                                  \tag{2}
```

For each integer $v$ round the entries of $A^{-1}v$ independently to a floor or ceiling with their original expectations. Subtract $A$ times the rounded vector from $v$. Each integer row error is a sum of centered independent variables with squared range lengths summing to at most $`4\|F\|_2^2`$. Hoeffding's inequality bounds the probability that its magnitude exceeds the real threshold inside the floor in (2) by $1/(e[w(w-1)+1])$. Two row errors depend on disjoint variables unless their row indices differ modulo $m$ by a difference of two support sites of $F$. Each row has at most $w(w-1)$ neighbors. The symmetric Lovász local lemma gives a rounding for which every absolute error is at most $D$. Translation and binary expansion finish the proof. For signed coefficients (2) needs at most $(\tfrac12\log_2 w+\tfrac12\log_2\ln(2w)+O(1))m$ sites, uniformly in the span of the relation.

## Near-maximal frequencies at the original prefix

For the bounded-$`w`$, bounded-$`C`$ class above, choose $0<\delta<1/2$ such that $-\delta\ln\delta-(1-\delta)\ln(1-\delta)<c$. Each prefix of length $t\le U$ contains at least $\delta t$ positions with distinct binary subset sums on those positions. Indeed, choose the lexicographically least binary representative of each endpoint. Any coordinate set shattered by these representatives has distinct subset sums. Otherwise two bit patterns there give the same reading, and the larger pattern can be replaced in a representative realizing it, contradicting minimality. The Sauer–Shelah bound and $\sum_{j\le\delta t}\binom tj\le\exp(t[-\delta\ln\delta-(1-\delta)\ln(1-\delta)])$ give the claim by (1).

Let $N_a$ count the frequencies $\xi\bmod q$ for which $|\sum_{j<a}\exp(2\pi i\xi x^j/q)|\ge a-1$. For $2\le a\le U+1$ the preceding dissociation gives

```math
                        N_a/q\le e^4\,2^{-\delta(a-1)} .                    \tag{3}
```

To verify (3), call the unit summands $z_j$ and let $\omega$ be the direction of their sum at a counted frequency. Then $\sum|z_j-\omega|^2\le2$, and each adjacent pair satisfies $|z_j+z_{j+1}|\ge1$. Thus $r_j=|z_j+z_{j+1}|^2/4$ lies in $[1/4,1]$ and $\sum(1-r_j)=\tfrac14\sum|z_j-z_{j+1}|^2\le2$. Using $\ln r_j\ge-2(1-r_j)$ gives $\prod r_j\ge e^{-4}$. This product is the squared Fourier transform of the fair binary $(a-1)$-site sum at $(x-1)\xi$. Multiplication by $x-1$ permutes residues modulo $q$, since any common prime factor of $x-1$ and $q$ would give $2=x^m=1$ there. Character orthogonality identifies the mean product with the collision probability. That probability is at most $2^{-\delta(a-1)}$ by conditioning on the bits outside the dissociated set.

## A largest-atom bound at every width

Assume just that $q\ge3$ is odd and $x^m=2\pmod q$. For $t\ge1$, write $E_t$ for minus the natural logarithm of the largest atom of the fair binary sum on the first $t$ powers of $x$. There is an absolute constant $c_1>0$ such that

```math
 E_t\ge c_1\frac{t\ln q}{t+\ln q+m\ln(2+m/\ln q)}.                        \tag{4}
```

In particular, if $m\le C\ln q$, then $E_t\ge c_C t$ throughout $1\le t\le\ln q$. Every such prefix therefore has at least $e^{c_Ct}$ distinct sums. The Parseval argument for (3) gives $N_a/q\le\exp(4-E_{a-1})$ because collision probability is at most the largest atom. This gives exponential decay at the original width for every qualifying root, independently of the existence or size of a signed relation. At short widths the common divisor of the signed returns gives a sharper dependence on $m/\ln q$. At prime moduli a more general rational-return theorem applies at logarithmic width. [Short-prefix estimate](the-binary-growth-exponent-at-prime-roots-of-two.md) · [Prime-field rational returns](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md)

Let $K$ be the kernel of evaluating $m$ integer coefficients at $x$ modulo $q$, and let $\Lambda$ be its image under the diagonal weights $2^{i/m}$ for $0\le i<m$. Every nonzero sublattice of $`2q^{1/m}\Lambda^*`$ has determinant at least one. Indeed $K$ has index $q$, and the map induced by multiplying by $T$ in $\mathbb Z[T]/(T^m-2)$ preserves $K$. This map is rationally irreducible by Eisenstein and becomes $2^{1/m}$ times an isometry in the weighted coordinates. These are precisely the hypotheses of the canonical-filtration argument for moving roots of two, which gives the claimed dual bound for this index. [Weighted lattice and its dual, equation (2)](../../research/lehmer-mahler-measure/binary-growth-at-moving-roots-of-two-in-a-prime-cycle.md#counting-and-covering-the-digit-box)

Apply the covering-radius theorem of Letwin, Reis and Rothvoss to $\Lambda/(2q^{1/m})$ and the unit ball of the one-norm. Under the stated determinant condition the covering radius is at most $\sqrt{2e/\pi}$ times the expected one-norm of a standard Gaussian vector, which is $m\sqrt{2/\pi}$. Undoing the scaling and then the weights, each of the $q$ cosets of $K$ has an integer representative of one-norm at most $R=3m q^{1/m}$. For $m=1$, centered representatives modulo $q$ also give this bound directly. [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/html/2610.29238v2#S1.Thm2)

For $j\ge1$ put $Q=2^j$. The first $jm$ binary sites give exactly the uniform digit cube $`\{0,\ldots,Q-1\}^m`$ by grouping sites modulo $m$. Translate a largest fiber in this cube by each of the $q$ representatives. The translated sets have distinct evaluations, and their integer unit cells have disjoint interiors. All these cells lie in $[0,Q]^m$ enlarged by the one-norm ball of radius $R$. Splitting the enlarged region by its coordinates outside the cube gives

```math
 q e^{-E_{jm}}\le
 \sum_{k=0}^m\binom mk\frac{(2R/Q)^k}{k!}
 \le \exp(2\sqrt{2mR/Q}).
\tag{5}
```

For the last inequality use $\binom mk\le m^k/k!$ and retain the diagonal terms in the square of the exponential series. Take the least $Q=2^j$ with

```math
 Q\ge96 q^{1/m}\max\{1,(m/\ln q)^2\}.
```

Then $E_{jm}\ge(\ln q)/2$ and $jm\ll \ln q+m\ln(2+m/\ln q)$ with an absolute implied constant. Split these $jm$ bits into $\lceil jm/t\rceil$ independent consecutive blocks. Each block is a unit multiple of a prefix of at most $t$ sites, so its largest atom is at least $e^{-E_t}$ by conditioning on the additional bits. Taking a largest atom in every block gives a single joint endpoint of probability at least $e^{-E_t\lceil jm/t\rceil}$. Thus $E_t\ge(\ln q)/(2\lceil jm/t\rceil)$, proving (4) also when $t>jm$.

If $m$ has a divisor $k$ with $(\ln q)/2\le k\le2\ln q$, then at every width

```math
                     E_t\gg\min\{t\ln q/m,\,\ln q\}.                       \tag{6}
```

Indeed $v=m/k$ gives $(x^v)^k=2$. The sites divisible by $v$ read a prefix of length $\lceil t/v\rceil$ at $x^v$. Conditioning on the other bits and using (4) for that prefix proves (6). In particular every power of two $m\ge\ln q$ has such a divisor.

## A composite modulus

For $F=T^2-T-1$, $m=7$ and $x=8$ modulo $55=5\cdot11$, both required congruences hold. The resultant has magnitude $55$, so this is the largest admissible scalar modulus. Here $B=3$, $b=2$, and the row sums are $5,4,3,3,3,3,3$. Formula (1) gives $U=15$. The exact support sizes from widths zero through eight are $1,2,4,7,12,20,33,48,55$, so the first full width is eight. With ten bits per coordinate, equation (5) bounds the largest atom by $1/\sqrt{55}$. Its exact mass is $21465302194862023700/2^{70}$.

```gp
F = T^2-T-1; m = 7; q = 55; z = Mod(8,q);
if(subst(F,T,z)!=0 || z^m!=2 || abs(polresultant(F,T^m-2))!=q,error("scalar congruences"));
A = matrix(m,m,i,j,polcoef(lift(Mod(F*T^(j-1),T^m-2)),i-1));
if(vector(m,i,sum(j=1,m,abs(A[i,j])))!=[5,4,3,3,3,3,3] || abs(matdet(A))!=q,error("row sums"));
S = [Mod(0,q)]; counts = [1];
for(j=0,7,S=Set(concat(S,apply(u->u+z^j,S)));counts=concat(counts,#S));
if(counts!=[1,2,4,7,12,20,33,48,55],error("binary coverage"));
v=vector(q,i,i==1); for(k=0,69,v=vector(q,i,v[i]+v[1+((i-1-lift(z^k))%q)]));
if(vecsum(v)!=2^70 || vecmax(v)!=21465302194862023700 || q*vecmax(v)^2>2^140,error("binary atoms"));
```
