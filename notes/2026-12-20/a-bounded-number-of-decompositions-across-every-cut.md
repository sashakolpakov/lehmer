# A bounded number of decompositions across every cut

Write $A_j(x)$ for the set of all binary readings $\sum_{i=0}^{j-1}b_ix^i$ and put $`A_0(x)=\{0\}`$. We construct subsets that contain every individual power and give full coverage after cutting the word at any site. Representation counts are counts of tuples of readings. Different words for the same reading give no extra multiplicity.

## A test with one set at a prime

Fix an integer $L\ge300$. For positive integral $t$ use primes $p$ of bit length $n=\lceil\log_2p\rceil$ and multipliers $x\in\mathbb F_p^\times$ with

~~~math
               Ln\le t<(L+1)n,\qquad\mathop{\mathrm{ord}}_p(x)\ge n .
~~~

Look for a set $B$ satisfying

~~~math
 \begin{gathered}
      \{0,1,x,\ldots,x^{t-1}\}\subseteq B\subseteq A_t(x),\qquad
                        B+x^t B=\mathbb F_p,
             \\ |B|\le K\sqrt p,\qquad |B+B|\le K|B|.                    \tag{1}
 \end{gathered}
~~~

The size bound in (1) means that the average number of representations $y=b+x^t b'$ is at most $K^2$.

**Theorem.** The following assertions are equivalent at this $L$.

1. Some nontorsion algebraic unit has log Mahler measure $H$ with $(\ln2)/(2(L+1))<H<(\ln2)/(2L)$.
2. For some fixed $K\ge1$, (1) holds at arbitrarily large $t$.
3. For some fixed $K\ge1$, at every sufficiently large $t$ there is an input satisfying (1) with order at least $p^{1/3}$ and with the additional properties below.

In assertion 3 one can use a single factorial language, meaning a collection of binary words closed under taking contiguous subwords, independent of $t,p,x$. It includes all words with at most one nonzero digit. Write $B_j$ for its readings at length $j$, including $`B_0=\{0\}`$. One can take $B=B_t$ and, simultaneously for all $0\le j\le2t$,

~~~math
   B_{2t}=\mathbb F_p,\qquad
   K^{-1}p^{j/(2t)}\le |B_j|\le Kp^{j/(2t)},\qquad
                         |B_j+B_j|\le K|B_j| .                         \tag{2}
~~~

For every $i,j\ge0$ with $i+j\le 2t$,

~~~math
    B_{i+j}\subseteq B_i+x^i B_j,\qquad
    K^{-1}|B_i|\,|B_j|\le |B_{i+j}|\le |B_i|\,|B_j| .                 \tag{3}
~~~

Every residue has at most $K$ representations in $B_i+x^i B_j$. Thus every cut of the full word gives between one and $K$ representations of **each** residue. These constants may depend on the chosen unit.

Consequently a uniform positive gap is equivalent to the existence of an $L$ for which the least possible $K$ in (1) tends to infinity along some sequence $t\to\infty$, taking an empty minimum as infinity. In the positive case the minimum actually tends to infinity through all lengths for some $L$. With no gap there is a unit in every displayed interval. Indeed take positive log measure smaller than the interval length and [multiply the conjugates in each torsion class](../2026-12-18/the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#simultaneous-sharpness). This preserves log measure and leaves distinct conjugates with nontorsion quotient. Raising to integer powers then multiplies the log measure by the exponent, so some power enters the open interval.

## From bounded doubling to a finite list

Assume (1) with $K$ fixed and $t\to\infty$. Write $kU$ for a sum of $k$ copies of $U$. For every integer $k\ge1$,

~~~math
                     |kB|\le k^{K^5}K^2 |B| .                         \tag{4}
~~~

Indeed put $S=B-B$ and take a maximal $X\subseteq2S$ with the translates $z+B$, $z\in X$, disjoint. By [Plünnecke–Ruzsa, Theorem 1.2](https://arxiv.org/pdf/1101.3507#page=2), $|S|\le K^2|B|$ and $|X||B|\le|3B-2B|\le K^5|B|$. Maximality gives $2S\subseteq X+S$. Hence $kB\subseteq kS\subseteq(k-1)X+S$, proving (4) by counting coefficient choices on $X$.

Put $m=Ln$, $A=A_m(x)$ and $q=\lfloor p^{1/(8K^5)}\rfloor$. Since $A\subseteq mB$,

~~~math
         |qA|\le |qmB|\le p^{5/8+o(1)} .
~~~

Use the [character and lift behind the doubling criterion](one-doubling-ratio-and-the-density-of-the-binary-set.md#getting-the-degree-from-one-character). In the [character estimate (3)](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#a-character-from-small-growth-of-an-arbitrary-set), take

~~~math
   g=\log_2(|qA|/|A|),\qquad
   J=\left\lfloor\frac q{10^4(1+\lceil g\rceil)^2}\right\rfloor
                           =p^{1/(8K^5)+o(1)} .
~~~

There exists $\xi\ne0$ modulo $p$ with centered representatives $y_i$ of $\xi x^i$ satisfying $|y_i|\le p/(16J)$ for $0\le i<m$. Indeed all the first $J$ multiples of each power lie in $JA$, where the character has phase of absolute value below $1/16$ in turns. Adding one multiple at a time cannot wrap around.

If $`r=\mathop{\mathrm{ord}}_p(x)<m`$, form the circulant matrix with entries $y_{(i-j)\bmod r}$ for $0\le i,j<r$. Every minor of order $l=\lceil16K^5\rceil$ is divisible by $p^{l-1}$ since the matrix has rank one modulo $p$. Subtract multiples of the first row of the minor from the other rows. Its absolute determinant is at most $l^{l/2}(p/(16J))^l<p^{l-1}$ by Hadamard on the original rows. Thus the rational rank is below $l$. But $Y(T)=\sum_{i<r}y_i T^i$ cannot be divisible by $\Phi_r$ since $Y(x^{-1})=r\xi\ne0$ and $x^{-1}$ has order $r$ modulo $p$. Thus the Fourier eigenvalues at all primitive complex $`r`$th roots are nonzero. The rank is at least $\varphi(r)$, tending to infinity since $r\ge n$. This excludes the short orders.

Now the [lift (4)–(5)](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#the-precise-measure-cutoff) gives a monic irreducible nontorsion unit polynomial $P$ with $P(x)=0$ modulo $p$ and

~~~math
   d=\deg P\le D\le \frac{g}{\log_2\lfloor(J+1)/2\rfloor-1}
                \le 6K^5,\qquad
            H=\ln M(P)<(\ln p)/m .
~~~

The last degree bound holds eventually since $g\le(5/8+o(1))n$. There are only finitely many such polynomials because $M(P)<2$ and their coefficients are bounded by $2^{d+1}$. At a root $\alpha$ of $P$ the lift gives $|A_w(\alpha)|=|A_w(x)|$ for some $m-D\le w\le m$, and $\ln|A_w(\alpha)|\ge wH$. By (4),

~~~math
   wH\le\ln|A_t(x)|\le\tfrac12\ln p+O_K(\ln t).
~~~

Thus on this finite list $H\le(\ln2)/(2L)$ eventually. Now $t^d e^{tH}<p$ for large inputs since $t<(L+1)n$. This bounds the absolute norm of every nonzero signed reading at $\alpha$ of width $t$, so no new binary equalities occur on reduction. By the [native estimate (6)](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#uniform-binary-counts-at-the-measure-cutoff), $\ln|A_t(x)|=\ln|A_t(\alpha)|=tH+O_K(\ln t)$. Since $|A_t(x)|\ge|B|\ge\sqrt p$, we obtain

~~~math
            \boxed{\displaystyle H=\frac{\ln p}{2t}
                            +O_K\left(\frac{\ln t}{t}\right).}          \tag{5}
~~~

Both endpoints in assertion 1 are excluded because $M(P)$ is an algebraic unit. Indeed its value up to sign is the product of the exterior roots, whereas a positive integer power of either proposed endpoint measure would be two. Finiteness and (5) now give assertion 1.

## The central boxes and a rule for every subword

Conversely take a unit $\alpha$ as in assertion 1, with $P$ its minimal polynomial, $d=\deg P$ and $\mathcal O=\mathbb Z[\alpha]$. Constants may now depend on $\alpha$. Use the real embedding space with one plane per nonreal conjugate pair, writing $z=\sigma\alpha$ for a coordinate. A box of radii $R_z$ means intervals and complex disks, with product of radii $V$ counting each plane twice. Write $b$ for the number of conjugates of modulus one, again counting both members of a pair.

For any ideal $I\subseteq\mathcal O$ of finite index $p'$, including $I=\mathcal O$, the ideal in the coordinates divided by $R_z$ has covolume $`\mathop{\mathrm{covol}}(\mathcal O)p'/V`$. Nonzero vectors have maximum modulus at least $(p'/V)^{1/d}$. Indeed the absolute norm of $u\in I$ is divisible by $p'$ when $u\ne0$ since $u\mathcal O\subseteq I$. Consequently

* every translate of the box contains $O_\alpha(1+V/p')$ points of any coset of $I$, by packing,
* if $V\ge C_\alpha p'$ every translate meets every coset, by Minkowski's second theorem.

For the second assertion the first minimum bound and the covolume bound give a last minimum $O_\alpha((p'/V)^{1/d})$. Round along $d$ independent vectors of that size. These are the [ideal covering estimates](../2026-12-19/every-compatible-order-point-and-ideal-class-at-a-fixed-binary-cardinality.md#covering-the-ideal-classes).

Put $h_j=\frac12\sum_{i=0}^{j-1}\alpha^i$ in the embedding space. Since $H<1/400$, the [hyperbolic central box theorem](thickness-and-full-density-for-hyperbolic-units.md#statements) and the [theorem with neutral embeddings](../2026-12-19/every-compatible-order-point-and-ideal-class-at-a-fixed-binary-cardinality.md) give $\rho>0$ such that for every sufficiently large $j$ all points $y\in\mathcal O$ satisfying

~~~math
      |\sigma(y-h_j)|\le
       \begin{cases}
             \rho\max(1,|z|^j),& |z|\ne1,
             \\ \rho j,& |z|=1
       \end{cases}                                                     \tag{6}
~~~

belong to $A_j(\alpha)$. The cardinality constraint in those theorems can be met by choosing a count near $j/2$ in the residue class of $y$ modulo $(\alpha-1)\mathcal O$. The latter quotient is cyclic generated by one, of fixed order $|P(1)|$.

For a fixed $C\ge1$ allow a binary word precisely when each contiguous segment, read from exponent zero, has modulus at most $C$ at every neutral embedding. This condition is empty if $b=0$. It defines a factorial language containing all words with at most one nonzero digit. Write $U_j\subset\mathcal O$ for the allowed readings at length $j$.

**Claim.** We can choose $C$ so that for all large $j$, $U_j$ contains every order point in the box about $h_j$ of radii

~~~math
              (\rho/4)\max(1,|z|^j)\quad (|z|\ne1),\qquad
                      R\quad (|z|=1),                                 \tag{7}
~~~

for some fixed $R>0$. The neutral radii do not grow with $j$.

If $b=0$ this follows directly from (6). Otherwise choose $R$ so large that $(\rho/4)^{d-b}R^b\ge C_\alpha$ in the covering estimate. Take a fixed block length $l_0$ large enough for (6) and for $\rho l_0\ge2R$. Partition $[0,j)$ into consecutive blocks of lengths between $l_0$ and $2l_0$.

For a target $y=h_j+u$ in (7), denote by $u_-$ the vector equal to $u$ in contracting coordinates and zero elsewhere. At each internal cut $k$ choose $Y_k\in\mathcal O$ of the form

~~~math
            Y_k=h_k+u_-+\alpha^k e_k,\qquad
    |\sigma e_k|\le
       \begin{cases}
          \rho/4,& |z|\ne1,
          \\ R,&|z|=1.
       \end{cases}
~~~

Here powers act coordinatewise. The product of the required radii is $(\rho/4)^{d-b}R^b$ since the absolute norm of $\alpha$ is one. Take $Y_0=0$ and $Y_j=y$. The same formula holds at the endpoints with $e_0=-u_-$ and $e_j=\alpha^{-j}(u-u_-)$, both within the prescribed bounds.

For consecutive cuts $k,k+l$ the order point

~~~math
          \alpha^{-k}(Y_{k+l}-Y_k)=h_l+\alpha^l e_{k+l}-e_k
~~~

satisfies (6), so it has a binary reading on this block. Concatenating these readings gives $y$. At the cuts, neutral prefix readings are bounded by $R+\max_{|z|=1}|1-z|^{-1}$. Between cuts add at most $2l_0$. Each segment at a neutral place is a difference of prefixes up to a factor of modulus one. Taking $C$ twice this last uniform prefix bound proves the claim.

## Counting and reducing to a prime

By geometric summation and the rule on the whole word, $U_j$ lies in the box about zero of radii $O_\alpha(\max(1,|z|^j))$ at every embedding. In particular for any fixed number of summands, all their sums and differences lie in a box with product of radii $O_\alpha(e^{jH})$. The packing and covering estimates give

~~~math
                    |U_j|\asymp_\alpha e^{jH},\qquad
                    |U_j+U_j|\ll_\alpha e^{jH}.                       \tag{8}
~~~

For the lower bound (7) has product of radii $c_\alpha e^{jH}$ with $c_\alpha>0$. Use a subbox of the same shape scaled down in each direction by a factor $O_\alpha(e^{-jH/d})$ with product of radii $C_\alpha$. One can pack $\gg_\alpha e^{jH}$ disjoint such boxes in (7), each containing an order point. Adjust the constants for the finitely many small widths.

Choose a constant $c>0$ so small that $2c C_\alpha\le c_\alpha$. At every large $t$ take

~~~math
                    X=c e^{2tH},\qquad X\lt p\le2X,\qquad P(x)=0\bmod p .
~~~

By the [prime ideal theorem for the fixed field](a-partition-factor-and-linear-amplification-of-equal-ranks-in-prime-cycles.md#producing-preimages-on-a-positive-proportion-of-primes), a positive proportion of primes in this interval have a root. We may require order at least $p^{1/3}$, since the log absolute norm of the product of $\alpha^i-1$ for $1\le i\le(2X)^{1/3}$ is $O_\alpha(X^{2/3})$. The strict inequalities in assertion 1 give $Ln\le t<(L+1)n$ for all sufficiently large $t$.

Reduce by the map $\mathcal O\to\mathbb F_p$ taking $\alpha$ to $x$. Its kernel is an ideal of index $p$. By (7) and covering, $B_{2t}=\mathbb F_p$. By packing the fibers on $U_j$ have size $O_\alpha(1)$ uniformly for $0\le j\le2t$ since $e^{jH}/p\le1/c$. Thus (8) gives (2), using $e^{jH}\asymp_\alpha p^{j/(2t)}$ throughout this range. Cutting an allowed word gives the inclusion in (3), and (2) gives the size comparison.

## How many decompositions a residue can have

Consider a partition of $N\le2t$ into $k$ consecutive blocks, with cuts $0=s_0<s_1<\cdots<s_k=N$. Allow arbitrary independent choices in $B_{s_i-s_{i-1}}$. In fact every residue has at most $K^k$ decompositions as

~~~math
                \sum_{i=1}^k x^{s_{i-1}} b_i,\qquad
                              b_i\in B_{s_i-s_{i-1}},                 \tag{9}
~~~

for a constant independent of $k$. It has at least one when $N=2t$. The following proof gives a constant bound for two blocks, as required after (3).

Choose a lift $a_i\in U_{s_i-s_{i-1}}$ of each $b_i$. The native sum $y=\sum_i\alpha^{s_{i-1}}a_i$ has nonneutral coordinates bounded by $O_\alpha(\max(1,|z|^N))$ by binary summation. Its neutral coordinates have modulus at most $kC$. Hence for a fixed residue the possible $y$ number $O_\alpha(1+k^b e^{NH}/p)=O_\alpha(1+k^b)$.

For a fixed $y$, compare all native decompositions to a reference one $(a'_i)$. At cut $s_i$ form the carry

~~~math
           r_i=\alpha^{-s_i}\sum_{j=1}^i
                       \alpha^{s_{j-1}}(a_j-a'_j)\in\mathcal O .
~~~

Here $r_0=r_k=0$. At each expanding embedding the prefix gives $|\sigma r_i|\le1/(|z|-1)$. At contracting embeddings the equal total lets us use the negative suffix, giving $|\sigma r_i|\le1/(1-|z|)$. At neutral embeddings the relation

~~~math
           \alpha^{s_i-s_{i-1}}r_i=r_{i-1}+a_i-a'_i
~~~

puts the next coordinate within $2C$ of a determined rotation of the preceding one. For fixed $r_{i-1}$ these constraints place $r_i$ in a translated box of fixed radii, so there are $O_\alpha(1)$ choices. The sequence of carries recovers all the $a_i$ by the same relation. This proves (9), absorbing the polynomial factor in $k$ into the exponential constant. Enlarging the constant to cover the two-block count gives all claims in assertion 3, including (1). Empty blocks only contribute the fixed reading zero.

The proof selects binary words, allowing every individual site. Simply deleting some of the sites can fail even before reduction. For a Salem number a missing power cannot be represented by the other sites. At the positive expanding root only earlier sites could occur, and at its reciprocal each earlier site is already too large. The open question in (1) is whether the necessary constants become unbounded for even one fixed $L$.
