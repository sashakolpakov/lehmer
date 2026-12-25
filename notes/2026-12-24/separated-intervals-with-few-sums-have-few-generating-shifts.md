# Separated intervals with few sums have few generating shifts

## A lower bound independent of the gaps

Let $S$ consist of $t\ge1$ integers and suppose the intervals $a+[0,m)$ for $a\in S$ are disjoint, with integer positions and $m\ge1$. Use either a nontorsion algebraic unit $x$, or an odd prime $p$ of bit length $n$ and a multiplier $x$ of order at least $n$ modulo $p$. In the prime case assume the union $I$ of the intervals lies in $[0,n)$. For independent fair bits $B_i$, put

~~~math
   N=tm,\qquad L=\ln(2N),\qquad
   s=-\frac1N\ln\max_y\Pr\left(\sum_{i\in I} B_i x^i=y\right),
                  \qquad z=ts .
~~~

**Theorem.** With absolute implied constants,

~~~math
 \boxed{\displaystyle
       s\gg \frac{1}{(z+L)^6 L^3}
       ,\qquad
       s\gg\min\{L^{-9},\,t^{-6/7}L^{-3/7}\}.}                      \tag{1}
~~~

The second bound uses the first with $z\le L$ and $z>L$ separately. Both inequalities hold also for $s=N^{-1}\ln|Y_I|$, where $Y_I$ is the ordinary subset sum set, with $z$ updated accordingly. Indeed the log support is at least the negative log maximum atom, and the first right hand side decreases with $s$.

For example, if $\ln|Y_I|\le C m\ln(1+t)$ for fixed $C$, then $z\le C\ln(1+t)$, so $t\ll_C L^9\ln(1+t)$. Taking logs gives $\ln(1+t)=O_C(\ln(2+L))$, hence $L=O_C(\ln(2m))$. Consequently

~~~math
              t\ll_C(\ln(2m))^9\ln\ln(4m)
                         \ll_C(\ln(2m))^{10}.                       \tag{2}
~~~

Thus for more blocks than this range the logarithmic lower bound in the [disjoint cube estimate](an-exact-sumset-bound-for-disjoint-blocks-at-the-first-collision.md#ordinary-sums-at-every-prime) can be multiplied by any fixed constant, with a corresponding constant in the threshold. The proof here uses the interval structure and requires no injective digit box. The rate in (1) can still tend to zero.

The structural step when the lifted degree is at least $m/2$ is to generate all positions by $O(z+L)$ integer shifts with polynomially bounded coefficients after one common dilation. It applies in particular to $m=D-1$ from the disjoint cube estimate for large $m$.

## A space of relations

Use the kernel in $\mathbb Z^I$ of evaluation at $x$. Minimize

~~~math
              \ln\det M+\tfrac18(N-\mathop{\rm rank} M)
~~~

over its sublattices, with covolume in the span, taking a greatest-rank minimizer. The [binary comparison (1)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) at the higher price $\ln\sqrt2$ bounds this cost by $48Ns$. The comparison holds in any abelian group. Let $U$ be the rational span of $M$, with $h(U)$ the log covolume of its saturated integer lattice and $r$ its codimension. Then

~~~math
                    r+h(U)\le384Ns=384mz .                           \tag{3}
~~~

If $s>1/768$, (1) is immediate and the original $t$ starts and the shift one already give the generator estimate. Otherwise (3) yields $\dim U\ge N/2$. In the prime case [the price one eighth lift](a-square-root-bound-on-arbitrary-rows-at-a-large-stride.md#one-lattice-for-all-subsets-at-the-prime) gives a nontorsion unit $\alpha$ reducing to $x$ at which every row of $M$ vanishes. In the unit case use $\alpha=x$.

Put $d=[\mathbb Q(\alpha):\mathbb Q]$ and $H=\ln M(\alpha)$, writing $M(\alpha)$ for Mahler measure. The [height estimate for relations (4)](a-hypersurface-of-controlled-measure-for-any-list-of-powers.md#a-model-that-preserves-the-relations) with the minimal polynomial of $\alpha$ gives $h(U)\ge H\dim U$. If $d<m/2$, the [one-variable estimate (1)](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) gives $s\gg H\gg L^{-3}$, proving (1).

This small degree case is excluded for large $m$ if the first $m$ powers have injective sums with digits $0,\ldots,m^4$. Indeed the readings at $\alpha$ are also distinct. At each real embedding and one from each complex pair the modulus of any reading is at most $m^5\max(1,|\sigma\alpha|)^m$. Boxes of side $1/2$ in the real and imaginary coordinates distinguish different readings by integrality of the absolute norm of their difference. Hence $(m^4+1)^m\le(C m^5)^d e^{mH}$, impossible for $d<m/2$ and bounded $H$ as $m$ grows.

## Counting sums of starts

Suppose $d\ge m/2$. We need a basis of $M$ whose log norms are polynomially bounded in $N$. For any subspace spanned by previously selected basis vectors, take the orthogonal projection of $M$ off that subspace. If its rank is $b$, its determinant is at most $e^{b/8}$ by testing the intersection with the subspace in the minimum. In this quotient choose a shortest nonzero vector, of norm at most $e^{1/8}\sqrt b$ by Minkowski, and lift it. It is primitive in the quotient so this procedure builds a basis. Reducing each lift by the earlier vectors in reverse order keeps every earlier orthogonal component within half the corresponding orthogonal length. All resulting norms are at most $e^{1/8}N$.

Apply the [hypersurface theorem (2) and (4)](a-hypersurface-of-controlled-measure-for-any-list-of-powers.md#a-model-that-preserves-the-relations) to $U$. For $m\ge2$ use the $t+1\le N$ shifts consisting of the starts and one, with input vectors $`e_a+i e_*`$ for $a\in S$ and $0\le i<m$. For $m=1$ use the $N$ starts with the standard basis. We obtain a free abelian group $G$, labels $g_i\in G$ mapping to $i$ under an integer homomorphism, and an irreducible Laurent polynomial $P$ whose logarithmic measure is at least $N^{-O(1)}$. In the fraction field of $\mathbb Q[G]/(P)$ the monomials $X^{g_i}$ obey every row of $U$, and the equation $P=0$ contains the marked point reading $X^g$ as $\alpha^{\ell(g)}$, where $\ell$ is the homomorphism.

For $m\ge2$ the quotient homomorphism in that theorem gives $g_{a+i}=g_a+i g$ for $0\le i<m$, where $g$ is the image of $`e_*`$ and $\ell(g)=1$. When $m=1$ omit $g$ below and set $T=1$.

Put $Z_a=X^{g_a}$ and $T=X^g$ when $m\ge2$. Form the matrix with one row per chosen basis row $u$ and columns indexed by starts,

~~~math
                C_{ua}(T)=\sum_{0\le i\lt m}u_{a+i}T^i .
~~~

Let $a_0$ be its nullity over the field just constructed. Its kernel contains $(Z_a)_{a\in S}$. If $a_0$ columns are free, no nonzero row of $U$ can be supported on the corresponding intervals restricted to their first $\min(d,m)$ positions. Indeed its polynomial row has entries zero on all pivot columns, so it is zero over the field. Evaluating its entries at the marked point gives polynomials in $\alpha$ of degree less than $d$, forcing all their coefficients to vanish. For $m=1$ the entries are constants. Thus

~~~math
               1\le a_0\le r/\min(d,m)\ll z .                      \tag{4}
~~~

A nonzero pivot minor yields by Cramer's rule expressions for $D(T)Z_a$ as linear combinations of the $a_0$ free coordinates with integral polynomial coefficients. Use the same minor $D(T)$ for every coordinate, including the free ones, taking $D=1$ for rank zero. Before evaluating $T$, all these polynomials have degree at most $tm=N$ and log of one plus coefficient $\ell^1$ norm $O(N\ln(2N))$. Indeed the entries have coefficient norm at most $e^{1/8}N^{3/2}$ and the determinant expansion has at most $t!$ terms.

Write $w=\lceil L\rceil$. Use all labels

~~~math
     \Gamma=w\{g_a:a\in S\}+\{i g:0\le i\lt m\},
~~~

where the first summand denotes exactly $w$ additions allowing repetitions, and the second is $`\{0\}`$ when $m=1$. Choose one such representation of each label. Multiply its monomial by $D(T)^w$ and expand using the preceding expressions. The resulting columns of integer coefficients, indexed by the formal power of $T$ and a monomial of degree $w$ in the free coordinates, have at most

~~~math
               B=(wN+m)\binom{a_0+w-1}{w}
~~~

rows. Every entry has log of one plus modulus $N^{O(1)}$ by multiplying the coefficient norm bounds. The log row norms are also $N^{O(1)}$ since $|\Gamma|\le mt^w$.

The rational kernel of this coefficient matrix is a space of relations on the distinct monomials of $\Gamma$ since $D(T)\ne0$ in the field. Its height is at most $B N^{O(1)}$ by Hadamard on independent rows and equality of complementary heights. It is at least $(|\Gamma|-B)N^{-O(1)}$ by the same hypersurface theorem, now using (4) there on these new labels. Mapping by $\ell$ gives

~~~math
           |wS+[0,m)|\le|\Gamma|
                      \le N^{O(1)}\binom{a_0+w-1}{w}.               \tag{5}
~~~

Here and below bounded $N$ can be handled by increasing absolute constants.

## A short list of generators

Choose a maximal subset $R\subseteq S$ such that different multisets of size $w$ from $R$ have sums differing by at least $m$. Their translates of $[0,m)$ are disjoint. With $b=|R|$ equation (5) implies

~~~math
 \left(\frac b w\right)^w\le\binom{b+w-1}w
       \le N^{O(1)}\binom{a_0+w-1}w
       \le N^{O(1)}\left(\frac{e(a_0+w)}w\right)^w.
~~~

It follows that $b\ll a_0+w\ll z+L$. For each $a\in S\setminus R$, adjoining $a$ produces two multisets witnessing failure of the defining separation. Their multiplicities of $a$ must differ, since otherwise one could cancel the common copies and pad both multisets by the same element of $R$. Thus for some $1\le u_a\le w$,

~~~math
          u_a a=\sum_{c\in R} b_{ac}c+e_a,\qquad
                 |b_{ac}|\le w,\quad |e_a|\lt m .
~~~

Let $D_0=\mathop{\rm lcm}(1,\ldots,w)$. We have $\ln D_0=O(w)$, for instance since the lcm through $j$ divides the product of the lcm through $\lceil j/2\rceil$ and $\binom{j}{\lfloor j/2\rfloor}$. To check divisibility, a prime power in $(\lceil j/2\rceil,j]$ contributes one further prime factor to the lcm, supplied by the binomial coefficient. Iterating gives the bound. Hence $D_0\le N^{O(1)}$ and every dilated position $D_0 i$ for $i\in I$ is a combination of $R$ and one with integer coefficients of size $N^{O(1)}$.

Choose any $`D_0`$th root of $\alpha$. It is a nontorsion algebraic unit and satisfies the same rows of $U$ on the dilated positions. Apply the [height lower bound (3)](a-hypersurface-of-controlled-measure-for-any-list-of-powers.md#a-model-that-preserves-the-relations) with these generators, using individual positions if the displayed list is longer than $N$. It gives

~~~math
        384 Ns\ge h(U)\gg\frac{\dim U}{((z+L)^2L)^3}.
~~~

Since $\dim U\ge N/2$, this proves (1).
