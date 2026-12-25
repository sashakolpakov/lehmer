# Concentration of starts when the binary sum count is small

## An inverse statement at every prime

Let $p$ be an odd prime of bit length $n$, let $x$ have order at least $n$ modulo $p$ and take $t$ disjoint intervals of length $m$ in $[0,n)$ with starts in $S$. Assume that the first $m$ powers give distinct sums for the digits $0,\ldots,m^4$. Define

~~~math
          Y=\sum_{a\in S}\sum_{i=0}^{m-1}\{0,x^{a+i}\},
     \qquad N=tm,\qquad l=\ln\ln(4N).
~~~

**Theorem.** Fix $K\ge1$. For all sufficiently large $N$, if

~~~math
               t\ge l^9,\qquad |Y|\le (1+t)^{Km},
~~~

then there is a partition of the starts into classes of sizes $t_1,\ldots,t_r$ with

~~~math
 \boxed{\begin{aligned}
       \text{diameter of each class}&\le m\exp(C_K l^2\ln(2l)),
        \\ \sum_{i=1}^r\ln(1+t_i)&\le \frac{\ln |Y|}{m}
                                       +40\frac{\ln t}{t}.
 \end{aligned}}                                                       \tag{1}
~~~

The diameter is ordinary distance in the exponents. In particular the starts lie in $O_K(\ln t)$ intervals of length $m^{1+o(1)}$. By the [progression cutoff (2)](a-single-long-coordinate-in-the-height-bound-for-progressions.md#the-one-progression-rate-for-a-growing-number-of-progressions), $t\ll_K(\ln(2m))^3/(\ln\ln(4m))^2$, so $\ln N\sim\ln m$ and $m\to\infty$ here.

Under the same lower bound on $t$, if $|Y|\le (C(1+t))^m$ for fixed $C\ge1$, then **all but at most $C-1+o(1)$ starts are in a single class**. To see this, take the largest class of size $u$ and write $v=t-u$. As $r=O_C(\ln t)$, we have $u\gg_C t/\ln t$. By (1),

~~~math
                (1+u)(1+v)\le C(1+t)e^{40(\ln t)/t}.
~~~

First $v=O_C(\ln t)$, then $1+v\le C+o(1)$. In particular $C<2$ forces every start into a single interval of the displayed diameter.

The estimate leaves open small growth when the starts are already concentrated, including consecutive blocks.

## A relation space that nearly preserves the count

Use the price $u=\ln t$ and a largest-rank minimizing lattice $M$ of relations at $x$ on the union of the intervals, with rational span $U$. As in the [argument for a growing number of intervals](an-exponential-surplus-for-disjoint-intervals-of-powers.md#a-growing-number-of-intervals), writing $h(U)$ for the log covolume of the saturation, we have

~~~math
      h(U)\le\ln\det M\ll_K m(\ln t)^2,\qquad
                 \mathrm{codim}\,U\ll_K m\ln t.                      \tag{2}
~~~

The common lift supplies a nontorsion unit $\alpha$ reducing to $x$ with $\ln M(\alpha)=o(1)$ and $\deg\alpha\ge m/2$, at which every row of $U$ vanishes. Indeed $\ln|Y|/N=O_K(\ln t/t)$, so the lift price exceeds $\ln t$. The box count in that argument gives the degree comparison. The same [successive orthogonal quotient construction](counting-the-starts-of-progressions-instead-of-all-the-positions.md#relations-available-on-every-subset) at price $u$ gives an integral basis of $M$ with norms at most $Ne^u=Nt$.

Let $Z$ be the set of binary readings in $\mathbb Q^N/U$. By the [Gaussian estimate (4)](an-exponential-surplus-for-disjoint-intervals-of-powers.md#lattice-estimates),

~~~math
                   |Z|\le |Y|\exp(40m(\ln t)/t).                     \tag{3}
~~~

## Compressing the start labels

Set $L=\max(t,\lceil\ln(2N)\rceil)$. By the progression cutoff, $\ln L=O_K(l)$. We need representations of the positions after one dilation $Q$, with first generator one and all other generators selected from $S$, such that

~~~math
          k=O_K(l),\quad Q\le L^{O(1)},\qquad
            |x_{a1}|\le m L^{O(1)},\quad
            |x_{aj}|\le L^{O(1)}\quad(2\le j\le k).                  \tag{4}
~~~

Here $x_a$ is the word for $Qa$, and the words for $Q(a+i)$ are $x_a+Qi e_1$.

We apply the [generator argument (8)–(9)](a-single-long-coordinate-in-the-height-bound-for-progressions.md#generators-at-the-scale-of-the-starts) to $U$ with two changes. First, in the initial hypersurface use the $t$ starts and step one, with size bound $2N$. The common log measure is $\gg((t+1)^2\ln(4N))^{-3}\gg L^{-9}$, giving the height bound $L^{-10}$ per dimension on all new labels. Use $w=\lceil\ln L\rceil$ in the sum count. With no other shifts the noise interval is $`V=\{jv:|j|\le mh\}`$ with $1\le h\le L^{20}$ and $v$ the step label. The determinant entries before collecting are bounded by $Nt$, so the log column one-norm is $O(wt\ln(2N))=O(L^3)$ and $\ln|wI+V|=O(L)$ for the set $I$ of start labels. The same calculation gives

~~~math
                 |wI+V|\le L^{20}|V|\binom{a_0+w-1}w ,
~~~

where $a_0$ is the nullity of the collapsed matrix on singleton starts.

Second, the first $\min(m,\deg\alpha)$ positions in each free progression can carry no nonzero row of $U$ supported on their union. The collapsed row on free coordinates must vanish and each polynomial entry specializes to zero at $\alpha$ in degree below $\deg\alpha$. Thus $`a_0 m/2\le\mathrm{codim}\,U`$ and $a_0=O_K(\ln t)$. The maximal separated multiset argument and the common denominator in the cited proof now give (4) with $k\ll a_0+w$. The dilation changes the unit to a $Q$-th root of $\alpha$.

## The equation can use only the step direction

Use the [one-long-coordinate construction](a-single-long-coordinate-in-the-height-bound-for-progressions.md#a-height-estimate-with-one-distinguished-variable) on these new words, with $T=L^{O(1)}$ large enough to include the whole intervals. Condition (3) there holds by (4). The construction supplies a saturated lattice $\Lambda\subseteq\mathbb Z^k$ of rank $j$, quotient $\pi:\mathbb Z^k\to G$, a homomorphism $\ell:G\to\mathbb Z$ taking $\pi(e_1)$ to one, and a primitive irreducible equation $P$ in $\mathbb Z[G]$ dividing every row polynomial. Let $\mu$ be its log measure. By (2) and the height inequality there,

~~~math
                    \mu\le h(U)/\dim U\ll_K(\ln t)^2/t .             \tag{5}
~~~

Moreover the independent minimizing rows of $\Lambda$ for the norm with first coordinate divided by $m$ have entries bounded by $m\lambda$ in the first column and $\lambda$ elsewhere, with

~~~math
              \ln\lambda\ll_K k\ln(2k)+\ln(2T)+l
                             \ll_K l\ln(2l)                           \tag{6}
~~~

by the [separating direction estimate](a-single-long-coordinate-in-the-height-bound-for-progressions.md#a-separating-direction). Use $\lambda=1$ when $j=0$.

Put $v_0=\pi(e_1)$. Suppose two terms of $P$ differ by an exponent outside $\mathbb Q v_0$ in $G\otimes\mathbb Q$. There is a direction perpendicular to $\Lambda$ with first coordinate zero that separates these two terms. Indeed the rational annihilator of this set of directions is exactly the span of $\Lambda$ and $e_1$. The last $k-1$ columns of the independent minimizing rows have full row rank, since their span cannot contain $e_1$. Cramer's rule on these columns gives an integral spanning list of directions of norm at most $(k\lambda)^k$ with first coordinate zero. One of them separates the two terms. Make it primitive.

In this direction the exponent span $d$ of $P$ is positive. It is bounded by the span of any nonzero row polynomial by divisibility. All first coordinates drop out, so

~~~math
                 1\le d\le 2k T(k\lambda)^k,\qquad
                    \ln(3d)\ll_K l^2\ln(2l) .
~~~

The [one-variable measure bound](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) gives $\mu\gg_K(l^2\ln(2l))^{-3}$, since the cyclotomic alternative is excluded by the marked point construction. This contradicts (5) for $t\ge l^9$ and $\ln t=O_K(l)$.

Since $\ell(v_0)=1$, the step is primitive in $G$. Hence up to a Laurent monomial, $P$ uses only the variable $X^{v_0}$. Partition the starts by the coset of $\pi(x_a)$ modulo $\mathbb Z v_0$. All terms from each interval stay in that coset. Multiplication by the univariate equation preserves the coset decomposition. Thus the part of every row on each class is separately divisible by $P$. Evaluating at the marked point gives a separate relation at $\alpha$ for each class, since the chosen root $\gamma$ has $\gamma^{Q(a+i)}=\alpha^{a+i}$. For an integral row of $U$ it also gives a separate relation at $x$ by reduction.

## Diameter and multiplication of counts

For two starts $a,a'$ in one class put $y=x_a-x_{a'}$. We have $\pi(y)=Q(a-a')v_0$ by applying $\ell$. Choose $j$ independent columns among the last $k-1$ columns of the minimizing rows and include the first column. Form the square minor of those rows followed by $y$. Replacing $y$ with $e_1$ gives a nonzero integer minor. The ratio of the first minor to the second is $Q(a-a')$, as $y-Q(a-a')e_1$ is in the rational span of the rows. Each term in the numerator uses only one entry in the long column. Thus

~~~math
       |Q(a-a')|\le 2mT(j+1)!\lambda^j
                              \le m\exp(O_K(l^2\ln(2l))).
~~~

The formula includes $j=0$ with the empty minor convention.

Finally if two binary words agree in $\mathbb Q^N/U$, their difference is integral and lies in $U$, so their prime readings agree separately on every class. Conversely every tuple of possible class readings is realized by some binary word, as the classes have disjoint sites. Hence $|Z|$ is at least the product of the numbers of prime readings on the classes. By the [exact disjoint block estimate](an-exact-sumset-bound-for-disjoint-blocks-at-the-first-collision.md#ordinary-sums-at-every-prime), these numbers are at least $(1+t_i)^m$. Combining with (3) proves (1).
