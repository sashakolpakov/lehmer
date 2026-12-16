# Affine lines through sums of two original powers

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, and $x\in\mathbb F_p^\times$ have order at least $n$. Let $Y$ count the distinct subset sums of the first $n$ powers starting at $1$. Label a geometric sum $U=x^i+x^{i+h}+\cdots+x^{i+(m-1)h}$ by the integer $s(U)=2i+(m-1)h$. Here $h,m\ge1$ and every index is in $[0,n)$. The label belongs to the displayed representation and is twice the center of its indices.

**Four-point test.** Suppose four distinct points on one line $v=au+b$, with $a,b\ne0$, have geometric sums as both coordinates. Label each point by $(s(u),s(v))$. If one pair of points has label $(s,t)$ and the other pair has a different common label $(s',t')$, then

~~~math
                         Y>\exp(n/55).
~~~

All eight progressions can have different lengths, strides and positions. More generally, on the graph of any fractional linear transformation other than $u\mapsto cu$ or $u\mapsto c/u$, **two different labels occurring three times each** already force the same bound. On a dilation $v=au$, two nonzero points with different label differences $t-s$ suffice.

There is a single-equality version for ordinary addition. Suppose $u+v=u'+v'$ and $u\ne u'$ in $\mathbb F_p$, with $u,u'$ geometric sums of label $s$ and $v,v'$ geometric sums of a different label $t$. Then $Y>e^{n/55}$. This remains true if the progressions use sites in $[0,7n)$ instead. For sums of at most two sites each one may use $[0,29n)$. For example, at $x=2$, the equality $2+9=5+6$ has the label pair $(2,3)$ on both sides: $2=2^1$, $5=1+2^2$, $9=1+2^3$, $6=2^1+2^2$. These same four words give the test at any eligible prime where their equality and the unequal inputs are observed.

For an arbitrary fixed $c\in\mathbb F_p^\times$, let $G_s$ be the set of distinct values of geometric sums in $[0,n)$ of label $s$. If $Y\le e^{n/55}$ then the map $(u,v)\mapsto u+cv$ on $G_s\times G_t$ is injective **except possibly at one value of $s-t$**. For $c=1$ the only possible exceptional difference is zero. Two collisions for the same $c$ with different differences $s-t$ certify growth even if their common outputs differ.

There is also a test using unlabelled two-site sums. Put $A=\{x^i:0\le i<n\}$ and $B=\{x^i+x^j:0\le i<j<n\}$. There is an absolute constant $C$ with the following properties whenever $Y\le e^{n/55}$.

* An affine line $v=au+b$ with $ab\ne0$ contains at most $Cn$ points of $B\times B$. It contains at most $C$ if $a\notin\{x^s:|s|<n\}$, $b\notin A$ and $-b/a\notin A$.
* Every $y\in\mathbb F_p^\times$ outside $\{x^s:|s|<n\}$ satisfies $|B\cap yB|\le Cn$. For $|s|<n$ the exact count is $|B\cap x^s B|=\binom{n-|s|}{2}$.
* The quotient set has size $|B/B|\asymp n^3$ and its multiplicative energy $\sum_{y\ne0}|B\cap yB|^2$ is of order $n^5$. The constants are absolute.

These give tests at the original prime and multiplier. The general growth problem remains open when all these bounds hold.

## Lifting incidence with no prescribed slope

Assume $Y\le e^{n/55}$. The all-prime inverse gives $n\ge256$ and a monic irreducible reciprocal unit polynomial $P$ with $P(x)=0\bmod p$, degree $d\le(\log p)/12$, and $H=\log M(P)<0.019$. For a root $\alpha$ of $P$, evaluation at $x$ defines a reduction $\mathbb Z[\alpha]\to\mathbb F_p$. A modular zero of a polynomial $F$ lifts to a zero at $\alpha$ whenever $d\log\|F\|_1+H\operatorname{span}(F)<\log p$, by the norm bound after trimming a monomial. The zero polynomial lifts automatically. Inversion $\sigma(\alpha)=\alpha^{-1}$ is a field automorphism, and $\alpha$ has infinite order. There are no nonzero relations of coefficient one-norm at most four at this reciprocal unit. In particular all two-site sums are nonzero and pairwise distinct both at $\alpha$ and at $x$. [Fixed-scale inverse and its norm bound](when-three-points-on-a-line-force-exponential-cyclic-subset-growth.md#how-far-a-sparse-modular-equality-lifts) · [Four-term exclusion](erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

The determinant of three rows $(u,v,1)$ is a sum of six signed products. For two-site sums, its coefficient one-norm is at most $24$ and its span at most $2(n-1)$. For geometric sums of arbitrary lengths, clear the six denominators $1-T^h$, one for each nonsingleton coordinate. Every term becomes a monomial times at most six binomials, using $(1-T^h)U(T)=T^i(1-T^{mh})$. The one-norm is at most $384$. Each nonsingleton step satisfies $h\le n-1$, so the degree after clearing is at most $8(n-1)$. These bounds give

~~~math
 \frac{d\log384+8(n-1)H}{\log p}
       < \frac{\log384}{12}+\frac{8(0.019)}{\log2}<1 .
~~~

The cleared determinant vanishes modulo $p$ at any collinear triple. The clearing factors are nonzero at $\alpha$, so the original triple is collinear there. Distinct modular inputs and outputs stay distinct when lifted. Two anchor points determine a unique native line $v=Du+E$ through all the points; its slope and intercept reduce to $a,b$ through denominators nonzero modulo $p$. In particular $D\ne0$ and $E\ne0$ when $ab\ne0$.

## Two points determine the possible repeated label

Reversal gives $\sigma(u)=\alpha^{-s}u$ and $\sigma(v)=\alpha^{-t}v$. Hence a point carrying $(s,t)$ satisfies, in the number field,

~~~math
     (\alpha^{-t}D-\alpha^{-s}\sigma(D))u
                           =\sigma(E)-\alpha^{-t}E .
~~~

At two distinct points with this label the two coefficients must vanish. Thus $\alpha^t=E/\sigma(E)$ and $\alpha^{t-s}=D/\sigma(D)$. They determine both integers because $\alpha$ has infinite order. This proves the four-point test. When the line passes through zero, the common slope lifts by the two-by-two determinant of the coordinates. Clearing its four possible denominators costs at most $32$ in coefficient one-norm and $6(n-1)$ in degree. The nonzero slope $D=v/u$ satisfies $D/\sigma(D)=\alpha^{t-s}$ at every point, giving the dilation test.

For the one-equality version in a window of length $T$, lift $F=u-u'+v-v'$. Clear only denominators of progressions with at least three sites. Each such step is at most $(T-1)/2$. In each summand the numerator or each used denominator costs at most two; if there is a two-term numerator with no denominator, at most three other denominators occur. Thus the cleared one-norm is at most $64$ and the degree is at most $3(T-1)$. At $T=7n$ the normalized norm bound is less than one, since $\log64/12+21(0.019)(256/255)/\log2<1$. When all sums have at most two sites, the one-norm is at most eight with no clearing, and $\log8/12+29(0.019)(256/255)/\log2<1$. Here $n\ge256$ and $(n-1)\log2<\log p$. A nonzero lifted difference $u-u'=v'-v$ would transform under reversal by both $\alpha^{-s}$ and $\alpha^{-t}$, an impossibility at distinct labels.

For general $c$ compare any two collisions using the ratio $(u-u')/(v'-v)$, which has nonzero numerator and denominator. Cross multiplication has eight signed terms, each a product of two sums. Among all eight input sums clear denominators of progressions with at least three sites. The resulting one-norm is at most $8\cdot2^8$ and the degree is at most $6(n-1)$. Its normalized norm bound is below one. Thus both ratios lift to one nonzero $D$, and $D/\sigma(D)=\alpha^{s-t}$ fixes their center difference.

## Three points determine a projective transformation

Let six distinct points with geometric-sum coordinates lie on one projective transformation with all six inputs and outputs finite. For any four, the determinant with rows $(1,u,v,uv)$ vanishes modulo $p$. In each of its 24 signed products exactly four individual coordinates occur, and each input or output on a specified row occurs at most once. Leave one-site and two-site sums as polynomials. Clear the denominators of all the longer sums among the eight coordinates. Every long sum has step at most $(n-1)/2$. A used long sum, after multiplying by its denominator, contributes a shifted binomial; an unused one contributes its denominator. Each used short sum costs at most two in coefficient one-norm. The cleared determinant therefore has one-norm at most $24\cdot2^8$ and degree at most $4(n-1)+8(n-1)/2=8(n-1)$. Its norm bound divided by $\log p$ is less than

~~~math
            \frac{\log(24\cdot2^8)}{12}+\frac{8(0.019)}{\log2}<1 .
~~~

Thus all four-point determinants lift. Three anchor points with distinct inputs and distinct outputs determine a unique projective transformation $f$ at $\alpha$. Indeed the transformations carrying either triple to $(0,1,\infty)$ can be written using differences of the respective coordinates, all nonzero modulo $p$. This also gives good reduction to the specified modular transformation. Every remaining native point is on its graph by the four-point determinant.

Write $D_c(z)=cz$. At any three distinct points with the same label $(s,t)$, reversal and agreement at three inputs give the identity of projective transformations

~~~math
                  \sigma(f)=D_{\alpha^{-t}}\,f\,D_{\alpha^s}.
~~~

A second triple with label $(s',t')$ would give $fD_{\alpha^{s-s'}}f^{-1}=D_{\alpha^{t-t'}}$. If either exponent difference is zero, both are zero. Otherwise these two dilations both have fixed point set $\{0,\infty\}$, so $f$ preserves this set. Such maps are exactly $z\mapsto cz$ and $z\mapsto c/z$, and their nonsingular reductions preserve the same set. This proves the six-point test.

## Uniform bounds on affine and multiplicative incidences

Write a native affine incidence as

~~~math
    \alpha^i+\alpha^j-D\alpha^k-D\alpha^\ell=E .
~~~

For $DE\ne0$, the number of solutions with no vanishing subsum on the left is absolutely bounded. Divide by $E$ and apply the unit-equation theorem to four variables in the rank-four group $\langle\alpha\rangle^4$. All coefficients may depend on the line. Each ordered solution fixes its four indices. The same theorem in two variables bounds the number of solutions to $c_1\alpha^u+c_2\alpha^v=1$ with both coefficients nonzero. [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://annals.math.princeton.edu/2002/155-3/p04)

A vanishing pair must match a term from each side of the slope, since two powers cannot sum to zero. It forces $D=\alpha^s$ with $|s|<n$. For each matching choice there are at most $n$ ways to choose this pair, while the remaining difference $\alpha^j-D\alpha^\ell=E$ has absolutely boundedly many possibilities by the two-variable theorem. A vanishing triple leaves a singleton equal to $E$. It requires either $E=\alpha^j$ or $-E/D=\alpha^\ell$ for an index in $[0,n)$. For each such choice the singleton index is fixed. Divide the triple equation by one term. Its two exponent differences have absolutely boundedly many possibilities by the same theorem, leaving at most $n$ simultaneous translations. These exhaust the vanishing subsums because $E\ne0$. Each of the three exceptional field equalities reduces to its stated prime-field condition.

For a line through zero, fix one pair of two-site sums to define its native nonzero slope $D$. Cross multiplication has one-norm at most eight and degree at most $2(n-1)$, hence all other pairs with the same modular ratio have this same native ratio. Dividing $\alpha^i+\alpha^j=D(\alpha^k+\alpha^\ell)$ by one term now gives a three-variable unit equation. Outside degenerate solutions each of its absolutely boundedly many exponent-difference patterns has at most $n$ translations. A degenerate solution has a cancelling pair and forces $D=\alpha^s$ with $|s|<n$. Conversely, when $y=x^s$ with $|s|<n$, multiply its modular binomial equality by a suitable monomial to obtain a four-term equality of span below $2n$. It lifts and the reciprocal-unit exclusion forces the two pairs to be identical after translating by $s$. Its count is exactly $\binom{n-|s|}{2}$, including zero when $n-|s|=1$. The shifts in this range are distinct since the first $30n$ powers are distinct at a slow multiplier.

The $O(n)$ shifts contribute $O(n^5)$ to the energy and the shifts $|s|\le n/2$ contribute $\gg n^5$. For all other ratios, use the $Cn$ bound times the sum of their multiplicities, at most $|B|^2$. Since $|B|=\binom n2$, Cauchy–Schwarz gives $|B/B|\gg n^3$. Every binomial ratio has the form $x^{i-k}(1+x^{j-i})/(1+x^{\ell-k})$, giving the matching upper bound by counting its three integer parameters.

## A sufficient finite-group problem at power-sized windows

Fix any real $L>0$. It suffices to prove the existence of one $c>0$ and a density-one set of primes such that, at every sufficiently large prime in this set, $Y\ge e^{cn}$ for every $x$ satisfying the following restrictions.

1. Its order exceeds $L\sqrt p$.
2. On the sites $[0,\lfloor Lp^{1/6}\rfloor)$, there is no equality $u+v=u'+v'$ with $u\ne u'$, $s(u)=s(u')\ne s(v)=s(v')$, where all four sums have one or two sites.
3. The same exclusion holds for geometric sums of arbitrary lengths and strides on $[0,\lfloor Lp^{1/6}/(\log p)^{2/3}\rfloor)$.

Under these restrictions the lower bound still concerns the first $n$ powers. Equivalently, in each of these windows the nonzero difference sets $G_s-G_s$ for different labels must be disjoint, where in the second condition $G_s$ is formed using one or two sites only. Here and below “nonzero difference sets” means the differences with zero removed.

To prove sufficiency, suppose the unrestricted all-prime exponential growth statement fails. The varying-scale inverse supplies reciprocal nontorsion units of arbitrarily small positive log Mahler measure $H$. Fix one such $\alpha$ of degree $d$. In characteristic zero, every specified equality of different center labels forces both pairwise differences to vanish, by the reversal identity above. If both vanish natively they vanish at every reduction and hence do not give the required unequal inputs. Thus it suffices to sieve the nonzero values of $F(\alpha)$ for $F=u-u'+v-v'$. At every scalar reduction of this fixed source the modular support is bounded above by the native support, which is $O_\alpha(n^d e^{nH})$ by counting in the embedding box. [Small-height sources, the support upper bound and weighted counting of marked reductions](when-three-points-on-a-line-force-exponential-cyclic-subset-growth.md#a-sufficient-restriction-on-a-power-of-the-prime)

At width $T$ translate all four progressions so that their smallest site is zero, since multiplying by a common power changes neither the equality nor whether the inputs differ. There are $O(T^5)$ patterns of endpoints. Choose which progression starts at zero, both integer labels and the other three starts. A start and label determine the end. For one or two sites the endpoints determine the polynomial. Its coefficient one-norm is at most eight after forming $F$. For general progressions, a positive width $w$ introduces at most $\tau(w)$ possible strides; give width zero one choice. The number of such patterns is actually $O(T^5\log^4(2T))$. To see this, call the first label $s$ after reordering whole pairs so that the zero start is in the first pair. The zero-start width is $s$, whose divisor count summed over $s\le2T$ is $O(T\log(2T))$. For each of the three remaining starts with fixed label $h$, summing its divisor count costs $O(T\log(2T))$ uniformly in $h$, because its possible nonnegative widths $h-2i$ are distinct and at most $2T$. The second label has $O(T)$ possibilities. This proves the count using $\sum_{w\le2T}\tau(w)=\sum_{k\le2T}\lfloor2T/k\rfloor$. General $F$ has coefficient one-norm at most $4T$.

On a dyad $X\le p<2X$, give each degree-one prime ideal of $\mathbb Q(\alpha)$ weight $\log p$. The total weight of scalar reductions is $(1+o_\alpha(1))X$ by the prime ideal theorem, after omission of finitely many primes dividing the index of $\mathbb Z[\alpha]$. For each nonzero $F(\alpha)$ its bad root weight is at most $\log|N F(\alpha)|\le TH+d\log\|F\|_1$. For one- and two-site sums take $T=\lceil L(2X)^{1/6}\rceil$; for general geometric sums take $T=\lceil L(2X)^{1/6}/(\log X)^{2/3}\rceil$. The preceding two counts give total exceptional weight

~~~math
                  O(L^6 H X)+o_{\alpha,L}(X)
~~~

with an absolute implied constant in the main term. Indeed $T^6\log^4(2T)=O(L^6 X)$ at the second width, and the $d\log(4T)$ term is lower order at each fixed source. To exclude orders at most $U=\lceil L\sqrt{2X}\rceil$, use the nonzero values $\alpha^j-1$ for $1\le j\le U$; the additional weight is $O(L^2 H X)+o_{\alpha,L}(X)$. Each rational prime carries at most $d\log(2X)$ weight. Choosing $H$ arbitrarily small in terms of $L$ leaves a positive proportion (depending on the source) of primes in each sufficiently large dyad carrying an eligible reduction with all three restrictions. Intersecting with any density-one set preserves a positive proportion. Choosing also $H<c$ contradicts the asserted restricted lower bound for these reductions, since $(\log Y)/n\le H+o_\alpha(1)$. This proves sufficiency.
