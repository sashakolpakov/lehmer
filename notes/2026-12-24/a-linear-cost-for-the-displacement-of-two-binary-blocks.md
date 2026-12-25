# A linear cost for the displacement of two binary blocks

## The number of unmatched directions

Let $p$ be an odd prime, $x,y\in\mathbb F_p^\times$ and $m$ a sufficiently large integer. Suppose the order of $x$ is at least $4m$, and

~~~math
       a(u)=\sum_{i=0}^{m-1}u_i x^i
          \quad\text{is injective on }[0,m^4]^m\cap\mathbb Z^m .
~~~

Write $`A=a(\{0,1\}^m)`$. Define

~~~math
       D(y)=
         \begin{cases}
           |\delta| & y=\pm x^\delta\text{ for an integer }|\delta|\lt m,
           \\ m &\text{otherwise}.
         \end{cases}
~~~

The exponent in the first case is unique by the order assumption. Thus $D(y)$ counts the terms of $y,yx,\ldots,yx^{m-1}$ that do not occur up to sign among $1,x,\ldots,x^{m-1}$.

**Theorem.** There is an absolute $c>0$ such that

~~~math
      \boxed{\displaystyle
        3^m \exp(cD(y))\le |A+y A|\le 3^m (4/3)^{D(y)}.}             \tag{1}
~~~

The upper bound counts three choices for each direction common up to sign and two for each unpaired term. For two disjoint intervals of powers with starting positions differing by $q$, take $y=x^q$. In particular, if $q$ lies at distance at least $m$ from every multiple of the order and, for even order, from every odd multiple of half the order, the lower bound is $(3e^c)^m$.

We write $E=\ln(|A+yA|/3^m)$. This is nonnegative by the [injective box estimate (2)](an-exact-sumset-bound-for-disjoint-blocks-at-the-first-collision.md#addition-of-a-cube-with-a-large-injective-box) with $S=2$ and $L=m^4$. All implicit constants in what follows are absolute.

## A signed matching from four corners

By the [translated overlap and graph dimension bounds (2), (10)](near-minimal-expansion-by-a-binary-cube-forces-an-overlap.md#consequences-for-two-blocks-of-powers) there are $`U\subseteq\{0,1\}^m`$, an injective map $`f:U\to\{0,1\}^m`$ given on $U$ by $f(u)=Mu+b$ with rational entries, and $z\in\mathbb F_p$ with

~~~math
             y a(u)=z+a(f(u))\quad(u\in U),\qquad
           e=m-\log_2|U|\ll E+m^{-3}.                                \tag{2}
~~~

Indeed the two evaluation maps are $ya$ and $a$, both injective on the required box. The graph estimate restricts the original overlap by fixing a most frequent pattern on the extra output coordinates. It uses no condition on the multiplier relating the maps.

We first show that $M$ differs from a signed permutation matrix by rank $O(e)$. Since the image contains $2^{m-e}$ distinct Boolean vectors, $\mathop{\rm rank}M\ge m-e$ by projection to independent coordinates.

Fix any subset $J$ of the input coordinates, with complement $K$. Draw $u,u'$ independently and uniformly on the bits in $J$, and $v,v'$ independently and uniformly on the bits in $K$, with all four draws independent. The probability that all four combinations belong to $U$ is at least $2^{-4e}$. Indeed this probability is the mean over $u,u'$ of the square of the fraction of common completions, and the mean fraction of common completions is at least $2^{-2e}$ by another application of Cauchy–Schwarz.

On this event the two vectors

~~~math
                  X=M_{*,J}(u-u'),\qquad Y=M_{*,K}(v-v')
~~~

have disjoint supports. Each output coordinate is Boolean at the four corners of an additive parallelogram. If both increments were nonzero then the range of the four numbers would be at least two.

Let $R$ be an inclusion-maximal set of rows that are linearly independent on $J$ and also linearly independent on $K$, and put $k=|R|$. For any $F\subseteq R$,

~~~math
            \Pr(X_F=0)\le 2^{-|F|},\qquad
            \Pr(Y_F=0)\le 2^{-|F|}.
~~~

Indeed after fixing the second draw and all but $|F|$ pivot bits of the first draw, at most one assignment works. By independence,

~~~math
   2^{-4e}\le\Pr(\mathop{\rm supp}X_R\cap\mathop{\rm supp}Y_R=\varnothing)
       \le \mathbb E\,2^{-|\mathop{\rm supp}X_R|}
       =2^{-k}\sum_{F\subseteq R}\Pr(X_F=0)\le(3/4)^k .
~~~

It follows that $k\ll e$. Partition the rows into $I$ and $I^c$ so that

~~~math
                    \mathop{\rm rank} M_{I,K}\le k,\qquad
                    \mathop{\rm rank} M_{I^c,J}\le k.
~~~

This is possible by maximality of $R$, assigning a row to $I$ when its restriction to $K$ lies in the span of the restrictions of $R$ there, and to $I^c$ otherwise.

Choose an invertible rational matrix $M'$ with $\mathop{\rm rank}(M'-M)\le e$ by filling out the rank. Both displayed cross ranks for $M'$ are at most $k+e$. Invertibility gives $\big||I|-|J|\big|\le k+e$ by considering the ranks of the column sets $J,K$. Adjust $I$ to have size $|J|$. Thus for every $J$,

~~~math
                 \min_{|I|=|J|}\mathop{\rm rank} M'_{I^c,J}
                            \le 2(k+e)\ll e .
~~~

Apply the [rank approximation lemma (5)](../2026-12-20/an-exponential-gain-from-two-power-bases-at-equal-ranks.md#from-coordinate-subspaces-to-one-matrix) to $M'$. We obtain a matrix $P$ with $P e_i=c_i e_{\pi(i)}$ for a permutation $\pi$ and rational weights $c_i$, possibly zero, such that $r=\mathop{\rm rank}(M-P)\ll e$. Here $e_i$ denotes a coordinate vector.

For $u\in U$ the vector $f(u)-Pu$ belongs to an affine space of dimension $r$ and takes at most four values per coordinate. Project to $r$ distinguishing coordinates to see that there are at most $4^r$ possible vectors. On a subset of size at least $2^{m-e-2r}$ this vector is constant. Whenever $`c_i\notin\{-1,1\}`$, the output bit at $\pi(i)$ is fixed on this subset. Indeed two different values would require $c_i$ times a difference of bits to be $\pm1$. There are at most $e+2r$ such coordinates by injectivity of $f$.

Replace all those weights by one and call the resulting signed permutation matrix $P_0$. Its rank distance to $M$ is $O(e)$. Repeating the same projection argument gives a subset $U_0$ of size at least $2^{m-O(e)}$ and an integral vector $b_0$ with

~~~math
             f(u)=P_0 u+b_0\quad(u\in U_0),\qquad
                   P_0 e_i=\sigma_i e_{\pi(i)},\quad \sigma_i\in\{\pm1\}.
~~~

Integrality follows by subtracting integral vectors at any one point of $U_0$.

## Bounding all errors at once

Write $\Sigma(w)$ for the set of binary sums of a list $w$ in $\mathbb F_p$, and set

~~~math
             w_i=yx^i-\sigma_i x^{\pi(i)},\qquad
                         H=\ln|\Sigma(w)| .
~~~

By (2) and the integral affine formula, all words $u\in U_0$ have the same sum on $w$. The [binary atom and support comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives

~~~math
                            H\ll e .                                 \tag{3}
~~~

For any positive $h<m$,

~~~math
        \ln|\Sigma((x^h w_i-w_{i+h})_{0\le i\lt m-h})|\le 2H            \tag{4}
~~~

because every such sum is a difference of an element of $x^h\Sigma(w)$ and one of $\Sigma(w)$.

We use a simple observation on lists of differences of signed powers. Suppose their two exponents are in one interval of $m$ consecutive integers, the first exponents all distinct and the second exponents all distinct. If there are $l$ nonzero terms then their binary sums number at least $2^{l/3}$. To see this, select a term and remove every term using either of its exponents, continuing until no nonzero term remains. A term with two different exponents removes at most three terms including itself, and a term with one repeated exponent removes only itself. The selected terms have disjoint supports with coefficients in $`\{\pm1,\pm2\}`$. Their binary choices give different integer coefficient vectors, and those vectors give different readings since differences of size at most two per coordinate are covered by the injective box, after multiplying out the common starting power.

## Comparing shifts on a rectangle

Consider any collection of $k$ pairs $(i,\pi(i))$ in which the inputs lie in an integer interval of length $l$ and the outputs in another interval of length $l$, with $1\le l\le m$. Call a pair matched if $w_i=0$. We claim that when $k\ge l/2$ and there are no matched pairs in the collection,

~~~math
                                l\ll H .                             \tag{5}
~~~

In fact partition each of its two intervals into halves of lengths at most $\lceil l/2\rceil$. Some product of two halves contains $a\ge k/4\ge l/8$ of the pairs. Give each of those $a$ points the label $(\pi(i)-i,\sigma_i)$.

For two of these points with inputs $i<i+h$, one has

~~~math
             x^h w_i-w_{i+h}
                 =\sigma_{i+h}x^{\pi(i+h)}-\sigma_i x^{\pi(i)+h}.
~~~

Both exponents on the right lie in a common interval of length at most $2\lceil l/2\rceil-1\le m$, independent of $i$ and $h$, because $h\le\lceil l/2\rceil-1$. The term is zero precisely when the two labels coincide, by box injectivity. For fixed $h$ the two lists of exponents are separately injective. The observation above and (4) imply that at most $6H/\ln 2$ of the pairs of points with this input difference have different labels. Summing over $h$, at most $O(l H)$ unordered pairs of points have different labels.

Let $a_0$ be the largest number of occurrences of any one label. The number of pairs of points with different labels is at least $a(a-a_0)/2$, so $a-a_0\ll H$. For a fixed label $(d,\sigma)$ all errors take the form

~~~math
                     w_i=(y-\sigma x^d)x^i .
~~~

If none are matched then this scalar is nonzero. The corresponding binary sums are all distinct by injectivity on the input interval, so $a_0\le H/\ln 2$. Since $l\le8a$ this proves (5). In fact the same argument shows that any collection with $k\ge l/2$ and $l$ larger than a fixed constant times $H$ has at least one matched pair.

## The displaced end of the interval

If $D(y)=m$, no pair can be matched. Apply (5) with $k=l=m$ to obtain $D(y)\ll H$.

Otherwise write $y=\sigma x^\delta$ with $|\delta|<m$. We may suppose $\delta\ge0$. Indeed for $\delta<0$, exchange the two lists by taking $y^{-1}$ and the inverse permutation with signs transported to its coordinates. The new errors are the old errors permuted and multiplied individually by $-\sigma_i/y$. Multiplying individual terms by signs just translates a binary sumset, so $H$ is unchanged, and $D(y^{-1})=D(y)$.

There is nothing to show for $\delta=0$. For $0<\delta<m$ the first $m-\delta$ inputs have

~~~math
              w_i=\sigma x^{i+\delta}-\sigma_i x^{\pi(i)}
                       \qquad (0\le i\lt m-\delta).
~~~

All exponents are in $[0,m)$. By the observation preceding (5), at most $3H/\ln 2$ of these errors are nonzero. The matched inputs among them use outputs in $[\delta,m)$. It follows that all but at most $3H/\ln 2$ inputs from $[m-\delta,m)$ have outputs in $[0,\delta)$. None of those last inputs can be matched, since the exponent $i+\delta$ is between $m$ and $2m-2$ and the order of $x$ is at least $4m$.

If $3H/\ln 2\ge\delta/2$, then $\delta\ll H$. Otherwise use (5) on the last inputs with outputs in $[0,\delta)$, taking $l=\delta$ and $k\ge\delta/2$. This proves $D(y)\ll H$ in every case.

Combining with (2) and (3) gives $D(y)\le C(E+m^{-3})$ for an absolute constant $C$. When $D(y)\ge1$ and $m$ is sufficiently large, $C m^{-3}\le D(y)/2$. This proves (1). The argument concerns two blocks. It does not give a uniform positive exponent per position for a growing number of blocks.
