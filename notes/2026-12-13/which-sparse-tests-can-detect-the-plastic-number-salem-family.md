# Which sparse tests can detect the plastic-number Salem family?

Let $B=X^3-X-1$, $C=1-X^2-X^3$ and $Q_N=X^N B-C$, with $N\ge8$. Fix $K\ge1$ and an integer $k\ge2$. Over the algebraic closure of **any** finite prime field, take a nonzero polynomial $S$ with at most $k$ terms and exponent span at most $KN$. Then at least one of the following holds.

1. The gcd of $Q_N$ and $S$, including multiplicities, has degree at most $(6+3K)\lceil N^{1/k}\rceil^{k-1}+2N/\lceil N^{1/k}\rceil$.
2. Every distinct root of $Q_N$ is a root of $S$. In this case the gcd has degree at least $N-3$.

**Six terms is the exact threshold for detecting a positive fraction of the degree along this family.** With at most five terms the first bound always applies. Thus for three, four and five terms the gcd degrees are respectively $O_K(N^{2/3})$, $O_K(N^{3/4})$ and $O_K(N^{4/5})$, uniformly in the coefficients and residue characteristic. The six-term test $S=Q_N$ attains the full degree at span $N+3$, within $KN$ for every fixed $K>1$ and all sufficiently large $N$. The Salem factors of these signed polynomials have degree $N+O(1)$ by the cyclotomic classification of Gross, Hironaka and McMullen. Consequently all the gcd fractions for tests of at most five terms vanish along the family, even though a constant fraction of the original marked positions always have distinct subset sums. [Gross, Hironaka and McMullen, Corollary 1.3](https://doi.org/10.1016/j.jnt.2008.09.021) · [Selection on the original positions and the binomial bound](a-signed-salem-family-with-small-binomial-gcds-at-every-prime.md)

## Simultaneous approximation of the exponents

Discard the initial monomial of $S$, since $Q_N(0)=-1$. Write $S=\sum c_i X^{m_i}$ with distinct $0=m_1<m_2<\cdots\le KN$. A monomial has trivial gcd, so assume there are at least two terms. Set $L=\lceil N^{1/k}\rceil$. Partition the unit cube in $k-1$ dimensions into $L^{k-1}$ boxes of side $1/L$. Apply the pigeonhole principle to the vectors of fractional parts $j m_i/N$ for $0\le j\le L^{k-1}$, omitting the zero exponent and padding with zeros if needed. This gives integers $1\le v\le L^{k-1}$ and $u_i,r_i$ such that

```math
 v m_i=N u_i+r_i,\qquad |r_i|\le N/L,\qquad
 u_1=r_1=0,\qquad -1\le u_i\le Kv+1.
```

Write $v=eh$, where $e$ is a power of the characteristic $\ell$ and $h$ is prime to $\ell$. Introduce indeterminates $Y,W$ and set

```math
 T=W^h B(Y^h)-C(Y^h),\qquad H=\sum_i c_i Y^{r_i}W^{u_i}.
```

The pairs $(r_i,u_i)$ are distinct since they recover $vm_i$. Multiplying $H$ by a Laurent monomial gives an ordinary polynomial of bidegree at most $(2N/L,Kv+2)$, with the same number of terms. Continue to denote this polynomial by $H$.

## An intersection on a curve

Put $R=C/B$. The cubics are coprime in every characteristic since $B+C=-X(X+1)$ and $B(0)=B(-1)=-1$. The cubic $B$ has a simple root in every characteristic. Otherwise it would be a cube $(X-b)^3$, which is incompatible with its coefficients of $X^2,X,1$, also in characteristic three. Thus $R(Y^h)$ has a simple pole, since $\ell\nmid h$. The polynomial $Z^h-1/R(Y^h)$ is Eisenstein for the valuation at that pole. Taking reciprocals gives irreducibility of $W^h-R(Y^h)$ over $\overline{\mathbb F}_\ell(Y)$. Coprimality of $B(Y^h)$ and $C(Y^h)$ makes $T$ primitive, so it is irreducible in the polynomial ring as well.

Suppose first that $T$ does not divide $H$. Their resultant in $W$ is a nonzero polynomial in $Y$, of degree at most

```math
 h\bigl(2N/L+3(Kv+2)\bigr).
```

Its polynomial Bézout identity remains valid after setting $W=Y^N$. On this graph $T=Q_N(Y^h)$ and $H$ equals $S(Y^v)$ times a Laurent monomial. For each common root $x$ of $Q_N$ and $S$ there are $h$ distinct $y$ with $y^v=x$. At each such $y$, the multiplicity of $Q_N(Y^h)$ equals the multiplicity of $Q_N$ at $x$. Indeed $Q_N$ has coefficients in the prime field and $Q_N(Y^v)=Q_N(Y^h)^e$. The multiplicity of $S(Y^v)$ at $y$ is $e$ times the multiplicity of $S$ at $x$, even for coefficients in the algebraic closure. Thus the resultant degree is at least $h\deg\gcd(Q_N,S)$. Cancel $h$ and use $1\le v\le L^{k-1}$ to obtain the first bound.

If $T$ divides $H$, substitution on the same graph shows that every distinct root of $Q_N$ belongs to $S$. Across all roots of $Q_N$ the total excess multiplicity is at most six. This gives the second bound. [Multiplicity bound from the derivative identity](a-signed-salem-family-with-small-binomial-gcds-at-every-prime.md#at-most-six-ordered-pairs-for-each-product-other-than-one)

## Why a relation on the curve requires at least six terms

Suppose $T$ divides a nonzero $H$ with at most five terms. Group its monomials by their pair of exponents modulo $h$. Multiplication by $T$ preserves each group since both exponents of every term of $T$ are divisible by $h$. Hence $T$ divides each nonempty group. Take one, remove a common Laurent monomial and replace $Y^h,W^h$ by $X,Z$. This gives a nonzero Laurent polynomial with at most five terms vanishing on $Z=R(X)$. Indeed every point on this graph with $X,Z$ finite and nonzero lifts to the original curve over the algebraic closure.

Group the terms as columns by their $X$ exponent and as rows by their $Z$ exponent. A single $X$ column cannot vanish since $R(X)$ is nonconstant. Two columns would give $A(R(X))+X^L D(R(X))=0$ after removing a monomial, with $L>0$ and $A,D$ nonzero Laurent polynomials. This would express $X^L$ as a rational function of $R(X)$. But $R(0)=R(\infty)=-1$, and $X^L$ takes different values at zero and infinity. Therefore there are at least three columns.

At $X=0$ the lowest column must contain at least two terms since $R(0)$ is finite and nonzero. At infinity the same applies to the highest column. Thus at least five terms occur, and under our assumption there are exactly five. Similarly a zero and a pole of $R$ at nonzero finite points force at least two terms in the lowest and highest rows. There are two or three rows, since a single row cannot give a polynomial relation in $X$ alone.

The three $X$ exponents can therefore be written as $0,j,L$ with $0<j<L$. The first and last columns contain two terms each, and the middle column contains one. At $X=0$, the first column is a binomial in $R(X)$, which must vanish there. Since $R(X)+1=-X(X+1)/B(X)$ has a simple zero at $0$, its vanishing order is precisely $\ell^{v_\ell(u)}$ where $u>0$ is the difference of that column's two $Z$ exponents. The middle term has order $j$, and the last column has order at least $L$. Therefore $j=\ell^{v_\ell(u)}$. Dividing the relation by $X^L$ at infinity gives the same result for $L-j$ using the last column, because $R+1$ has a simple zero at infinity as well. In particular both $j$ and $L-j$ are powers of $\ell$.

If there are two $Z$ exponents, the first and last $X$ columns already contain all four corners of the rectangle of exponents. If there are three $Z$ exponents, each extreme $Z$ row has two terms. The top row must vanish at every pole of $R$: divide by the largest power of $R$ and specialize at that pole. The bottom row must likewise vanish at every zero of $R$. Both the zeros and the poles include at least two distinct nonzero points because $B$ has at least two distinct roots and $C$ is its reciprocal. A binomial with exponent difference $j$ or $L-j$ has only one distinct root in the multiplicative group, since each difference is a power of $\ell$. Thus both extreme rows span the full difference $L$, again giving the four corners.

Now each of the two exterior $X$ columns has the **same** difference $M>0$ of $Z$ exponents. The orders already computed give $j=L-j=\ell^{v_\ell(M)}$. At least one extreme $Z$ row consists of its two corner terms alone. Consequently all distinct zeros of $B$, or all distinct zeros of $C$, have the same $L$-th power, with $L=2\ell^{v_\ell(M)}$. Since Frobenius is injective and $C$ is reciprocal to $B$, all roots of $B$ must have the same square. In characteristic two, this would allow only one distinct root. In odd characteristic, the only possibility is a pair $b,-b$ with one of multiplicity two. The sum of the three roots would be $b$ or $-b$, contradicting the zero quadratic coefficient of $B$. This eliminates every five-term multiple and proves the threshold.
