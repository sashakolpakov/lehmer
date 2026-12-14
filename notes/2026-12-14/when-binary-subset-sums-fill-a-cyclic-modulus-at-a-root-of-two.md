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

## A composite modulus

For $F=T^2-T-1$, $m=7$ and $x=8$ modulo $55=5\cdot11$, both required congruences hold. The resultant has magnitude $55$, so this is the largest admissible scalar modulus. Here $B=3$, $b=2$, and the row sums are $5,4,3,3,3,3,3$. Formula (1) gives $U=15$. The exact support sizes from widths zero through eight are $1,2,4,7,12,20,33,48,55$, so the first full width is eight.

```gp
F = T^2-T-1; m = 7; q = 55; z = Mod(8,q);
if(subst(F,T,z)!=0 || z^m!=2 || abs(polresultant(F,T^m-2))!=q,error("scalar congruences"));
A = matrix(m,m,i,j,polcoef(lift(Mod(F*T^(j-1),T^m-2)),i-1));
if(vector(m,i,sum(j=1,m,abs(A[i,j])))!=[5,4,3,3,3,3,3] || abs(matdet(A))!=q,error("row sums"));
S = [Mod(0,q)]; counts = [1];
for(j=0,7,S=Set(concat(S,apply(u->u+z^j,S)));counts=concat(counts,#S));
if(counts!=[1,2,4,7,12,20,33,48,55],error("binary coverage"));
```
