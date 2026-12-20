# Sharp integer relations on the coefficients and powers of a Salem number

Fix a Salem number $\beta$ of degree $D=2r$, and put $H=\ln\beta$. Two subset sum questions have exact exponential rates as the positive integer stride $q$ tends to infinity.

* Take **any** $s\ge2$ coefficients in the first half of the minimal polynomial of $\beta^q$, including the middle as an available position. The smallest nonzero integer relation on those $s$ numbers has maximum coefficient $\exp(qH/(s-1)+o(q))$.
* Take any $D+1$ different nonnegative integers $e$ and use the powers $\beta^{qe}$. The smallest nonzero integer relation on them has maximum coefficient $\exp(qmH+o(q))$ for an integer $m\ge1$ computable from the positions alone. **Only consecutive positions give $m=1$.** Removing a single interior position from $D+2$ consecutive positions gives $m=2$.

Both conclusions hold along all large strides, including primes. We give the [finite prime-cycle consequence](#consequences-in-a-prime-cycle) for the [early binary collision test](one-early-binary-collision-and-one-prime-stride-at-every-degree.md#two-lists-in-a-prime-cycle). In particular the factor two after skipping a site holds with the original multiplier and the unmodified powers. The threshold for how large $q$ must be can depend on the Salem number and the positions. The proof does not establish a uniform positive lower bound on $H$.

## Coefficient sums

Choose one root from every reciprocal pair of conjugates, denoted $\gamma_1=\beta,\gamma_2,\ldots,\gamma_r$. Let $K$ be the splitting field. At each complex embedding of $K$ exactly one $\gamma_i$ has log modulus $H$ or $-H$ and all others have modulus one. The $\gamma_i$ are multiplicatively independent even modulo torsion. Indeed one can send any chosen $\gamma_i$ to $\beta$ and take absolute values. In particular all the powers retain degree $D$.

Write $X=(X_1,\ldots,X_r)$, $Z_i=X_i+X_i^{-1}$, and

~~~math
    P(X,T)=\prod_{i=1}^r(T^2-Z_iT+1)=\sum_{i=0}^{D} f_i(X)T^i,
       \qquad c_i(q)=f_i(\gamma_1^q,\ldots,\gamma_r^q).
~~~

Thus $c_i(q)$ are integers and $c_i(q)=c_{D-i}(q)$. The polynomials $f_0,\ldots,f_r$ are linearly independent over $K$. In the $Z$ variables their top homogeneous parts are the signed elementary symmetric polynomials of distinct degrees.

For $`I\subseteq\{0,\ldots,r\}`$ of size $s\ge2$ put

~~~math
 B_I(q)=\min\{\|a\|_\infty:0\ne a\in\mathbb Z^I,
                                     \ \sum_{i\in I}a_i c_i(q)=0\}.
~~~

**Theorem 1.** For every such $I$,

~~~math
                 \lim_{q\to\infty}q^{-1}\ln B_I(q)=H/(s-1).          \tag{1}
~~~

For the upper bound, $|c_i(q)|\le 2^D e^{qH}$. There are $(B+1)^s$ digit vectors in $[0,B]^I$ and at most $1+2sB2^D e^{qH}$ distinct integer sums. Pigeonholing proves the required upper limit. The lower bound will use a polynomial space of relations where an entire box of translates can be counted together.


## A height bound using all persistent relations

Here and below $\gamma^q$ denotes the point with coordinates $\gamma_j^q$. Consider any sequence, along an infinite set of $q$, of nonzero vectors $a(q)\in\mathbb Z^s$ with

~~~math
                     q^{-1}\ln\|a(q)\|_\infty\longrightarrow\theta<\infty .
~~~

Pass to a subsequence on which for every row $G$ of $s$ Laurent polynomials over $K$ the test $G(\gamma^q)a(q)=0$ is eventually constant in truth value. This follows by diagonal selection since $K$ is countable.

Every nonzero Laurent polynomial evaluated at $\gamma^q$ is eventually nonzero. Indeed the exponential bases in the resulting sum are units with no torsion ratios. At a place above two, take a common power putting all bases in $1+4\mathcal O$ in the local field. In each progression modulo this power the sum interpolates by a convergent power series on $\mathbb Z_2$ via the logarithm and exponential. It is not identically zero by Vandermonde on consecutive indices in the progression. Project the coefficients onto a $\mathbb Q_2$-coordinate for which the series is nonzero. It has only finitely many zeros by [Strassmann's theorem](https://kconrad.math.uconn.edu/blurbs/gradnumthy/strassmannapplication.pdf).

Consequently the rows giving eventual zero form the Laurent polynomial part of a subspace $W\subset K(X)^s$, obtained by allowing rational functions. Write $k=\dim W$ and $b=s-k\ge1$, and assume $k>0$. Take the full list of maximal minors of a basis matrix of $W$, clearing denominators and removing the common Laurent polynomial gcd. This primitive list of Plücker coordinates is unique up to a nonzero scalar times a monomial. Let $\mu_j$ be the difference between the highest and lowest exponent of $X_j$ occurring anywhere in the list.

Galois acts on $K$ and simultaneously by signed permutations of the variables, according to its action on the $\gamma_j$. It preserves $W$ because the $a(q)$ are rational. Its permutations act transitively on the reciprocal pairs. Thus all $\mu_j$ are equal to a common integer $\mu$.

**Lemma.** Under these hypotheses,

~~~math
                           \boxed{\displaystyle
                         b\theta\ge \frac{H\mu}{2}.}                  \tag{2}
~~~

We prove this by counting which coordinates may be omitted in the Subspace Theorem. Taking just the original relations once would charge separately for every monomial in them.

### Coordinate choices at an archimedean place

Let $\mathcal B=[0,L)^r\cap\mathbb Z^r$. Use the vector of algebraic integers

~~~math
                 y_q=(a_i(q)(\gamma^v)^q)_{1\le i\le s,\ v\in\mathcal B},
                 \qquad \gamma^v=\prod_j\gamma_j^{v_j}.
~~~

Its eventual linear relations over $K$ are exactly the coefficient rows $W_{\mathcal B}$ of the members of $W$ supported in $\mathcal B$. Let $V$ be their annihilator in $K^{sL^r}$ and $n_L=\dim V$. The vectors eventually belong to $V$ and no proper fixed subspace of $V$ contains infinitely many of them, by stabilization.

At each archimedean place choose an embedding $\sigma$. Write $\ln|\sigma\gamma^v|=\varepsilon Hv_j$ with $\varepsilon=\pm1$ and $j$ depending on that place. Give a coordinate with exponent $v$ the centered weight

~~~math
                        \varepsilon(v_j-(L-1)/2).
~~~

Omit a set of coordinate indices giving a nonzero maximal minor of $W_{\mathcal B}$ with maximum possible sum of weights. Denote the sum by $U_\sigma(L)$. The remaining $n_L$ coordinates are independent forms on $V$ by complementary minors. The weights sum to zero before omission. The uncentered sum of the retained exponents with sign is therefore $-U_\sigma(L)+n_L\varepsilon(L-1)/2$.

Normalize archimedean logs by $\omega_\sigma=[K_v:\mathbb R]/[K:\mathbb Q]$, counting a complex pair once. The signs average to zero, since $\sum_j\ln|\sigma\gamma_j|=\varepsilon H$ and the $\gamma_j$ are units. It follows that

~~~math
                    n_L\theta\ge H\sum_\sigma\omega_\sigma U_\sigma(L).
                                                                        \tag{3}
~~~

Indeed if this failed, the product of the retained forms over all archimedean places with normalized absolute values would be at most $\exp(-cq)$ for some $c>0$. Use any fixed independent set of $n_L$ coordinates on $V$ as variables. Their values are integral over $\mathbb Z$ and their absolute projective height is at most $\exp(C_L q)$ for fixed $L$. The [Subspace Theorem in the form (1.1) of Evertse and Ferretti](https://math.leidenuniv.nl/reports/files/2010-17.pdf#page=2) then puts them in finitely many proper subspaces. In that formula the product of the archimedean maxima is at least the projective height by integrality, so the exponential saving gives the required positive exponent. This contradicts stabilization. It suffices to use large $L$, for which $n_L\ge bL^r$ by projecting $W$ onto $k$ independent coordinates.


### The weight saved by the omitted coordinates

Fix the distinguished variable $T=X_j$ and first allow the other variables to range over a box of side $R$, keeping nonnegative $T$ exponents unbounded. The permissible rows in $W$ form a saturated submodule of $K[T]^{sR^{r-1}}$ by collecting the transverse coefficients. Indeed division by a common polynomial in $T$ preserves membership in $W$ and the transverse support.

Take a polynomial basis with independent leading coefficient vectors, of respective row degrees $\delta_i(R)$. Such a basis exists over the principal ideal domain $K[T]$. Starting from any basis, a dependence of leading vectors lets us reduce a row of highest degree in that dependence by subtracting polynomial multiples of the others. This decreases the total degree. The constant coefficient vectors are also independent, since a nontrivial constant combination divisible by $T$ would contradict saturation upon division by $T$ and expansion in the basis.

For $T$-degree below $L$ the rows and shifts comprising a vector space basis are now exactly the shifts $0,\ldots,L-1-\delta_i(R)$ of each basis row. Indeed the independence of leading vectors precludes any further cancellation of highest degrees. Thus the dimension is

~~~math
                 d_R(L)=\sum_i (L-\delta_i(R))_+ .
~~~

For the positive sign, choose pivot columns at the highest degree of each shifted row. This is possible by independence of the corresponding leading vectors within each degree and block triangularity. It maximizes the weight since no determinant term can use an exponent above its row degree. For the negative sign choose lowest degrees using the independent constant vectors. Both signs give the same centered sum, so for the cube

~~~math
              U_\sigma(L)=\frac12\sum_i
                               (L-\delta_i(L))_+\delta_i(L).          \tag{4}
~~~

To bound this from below, take the coefficient field $K'=K(X_i:i\ne j)$ and the saturated module $W\cap K'[T]^s$. It has rank $k$. Choose a basis as above of degrees $\delta_1,\ldots,\delta_k$. Then

~~~math
       \sum_i\delta_i=\mu_j,\qquad
       \lim_{R\to\infty}\frac{d_R(l)}{R^{r-1}}
                      =\sum_i(l-\delta_i)_+\quad(l\text{ fixed}).    \tag{5}
~~~

For the first equality the maximal minors of a saturated basis have gcd one by Smith normal form. One has degree $\sum_i\delta_i$ by leading independence and one has nonzero constant term. This computes the width of the primitive Plücker tuple, since localizing in the other variables leaves no common nonunit factor in $K'[T,T^{-1}]$ by Gauss's lemma.

For the limit take rows of $T$-degree less than $l$ over $K'$. Their dimension is the right side. Project onto that many independent scalar coordinates in $K'^{sl}$ to obtain the upper bound, since each selected coordinate has at most $R^{r-1}$ transverse coefficients. For the lower bound clear transverse denominators in a fixed basis of these rows. Each basis row then admits at least $(R-O_l(1))^{r-1}$ transverse monomial shifts in the box. All the shifts are independent over $K$ by independence of the basis over $K'$.

Taking second differences in $l$ in (5) gives convergence of the number of occurrences of each fixed degree among the $\delta_i(R)$, divided by $R^{r-1}$, to its multiplicity among the $\delta_i$. Degree zero uses $d_R(1)$. Keep just these finitely many degrees in (4). This gives

~~~math
              \liminf_{L\to\infty}U_\sigma(L)/L^r\ge \mu_j/2 .
~~~

Finally $\dim W_{\mathcal B}=kL^r+O(L^{r-1})$ by the same projection and shift argument on all variables with a fixed Laurent basis of $W$. Thus $n_L/L^r\to b$. Dividing (3) by $L^r$ proves (2).


## Why two units of width are necessary

Apply (2) to shortest relations on the $s$ coefficients along a subsequence realizing the lower limit. Here $W$ contains $`(f_i)_{i\in I}`$, so $k\ge1$. If $\mu\le1$, translate the primitive Plücker tuple by a single monomial so all its terms have each exponent zero or one. Choosing any $k$ columns with nonzero minor and one further column produces a nonzero vector annihilating $W$ by the cofactor formula. Its entries, up to signs and zeros, are members of this translated tuple. In particular there would be an identity

~~~math
                   \sum_{i\in I} A_i(X) f_i(X)=0
~~~

with multiaffine $A_i$, not all zero.

The squarefree monomials in the $X_j$ are independent over $K(Z_1,\ldots,Z_r)$. They span since $X_j^2-Z_jX_j+1=0$, and the extension has degree $2^r$ since all independent variable inversions act on it. Equating the squarefree monomial coefficients thus gives constant linear dependences among the $f_i$, impossible. This proves $\mu\ge2$, so $\theta\ge H/b\ge H/(s-1)$ as claimed.

## A full interval of integers at the first collision scale

For $t>0$ let $A(q,t)$ be the set of sums on the $s$ coefficients with digits from zero through $\lfloor e^{qt}\rfloor$. Then

~~~math
               \lim_{q\to\infty}q^{-1}\ln|A(q,t)|
                    =\min(st,t+H).                                   \tag{6}
~~~

In fact the two upper bounds follow by counting words and bounding the range. For $t<H/(s-1)$ the map is eventually injective. For $t\ge H/(s-1)$ let **all** $s$ digits use the box at any positive rate $u<H/(s-1)$, which is injective. Add successive multiples of $2s\lceil e^{qu}\rceil$ to a coordinate of largest absolute coefficient, staying within the box at $t$. Translating by one step exceeds the diameter of the smaller sumset, so the translates are disjoint. This yields rate $su+t-u$. Letting $u$ increase to $H/(s-1)$ proves (6) also at equality.

When $0\in I$ there is a stronger covering statement. The integer kernel has rank $s-1$ and covolume $`\|(c_i(q))_{i\in I}\|_2`$ since $c_0=1$. For instance this follows by using the $s-1$ rows $e_i-c_i(q)e_0$ as a basis. Its log covolume is at most $qH+O_D(1)$. By (1) and Minkowski's second theorem **all** successive minima have log $qH/(s-1)+o(q)$, and the log covolume is $qH+o(q)$.

Consequently every integer of magnitude at most $e^{qsH/(s-1)}$ is represented with signed digits of size $\exp(qH/(s-1)+o(q))$, uniformly over the target. Indeed the real solution parallel to the coefficient vector has length at most this bound. Subtract it from any integer solution, then round the coordinates of the difference in a real basis of independent short kernel vectors. Subtracting the rounded kernel vector from the integer solution gives the claim.

## The exponent for any fixed list of positions

Let $E$ consist of $D+1$ different nonnegative integers. Subtract its least member. This does not affect relations. Define

~~~math
       C_E(q)=\min\{\|a\|_\infty:0\ne a\in\mathbb Z^E,
                                      \ \sum_{e\in E}a_e\beta^{qe}=0\}.
~~~

For each $e\in E$ take the column of coefficients of the remainder of $T^e$ modulo $P(X,T)$ in the basis $1,T,\ldots,T^{D-1}$. This gives a $D$ by $D+1$ polynomial matrix over $\mathbb Q[Z_1,\ldots,Z_r]$. Form its signed maximal minors $A_e(Z)$, dividing the list by its polynomial gcd. Put

~~~math
                      m(E)=\max_e\deg_{Z_1} A_e .
~~~

**Theorem 2.** Every list of at most $D$ distinct nonnegative exponents gives rationally independent powers at all sufficiently large $q$ for that list. For $|E|=D+1$,

~~~math
        \boxed{\displaystyle
             \lim_{q\to\infty}q^{-1}\ln C_E(q)=m(E)H.}                \tag{7}
~~~

We have $m(E)\ge1$, with equality exactly for consecutive positions. If $E$ is obtained from $D+2$ consecutive integers by removing one interior position, then $m(E)=2$.

### The primitive tuple

For any $D$ columns, evaluation at the formal roots $X_i,X_i^{-1}$ turns the minor into a generalized Vandermonde determinant divided by the usual Vandermonde. Its numerator is nonzero. Assign to the $X_i$ distinct positive real weights and to their inverses the opposite weights. All $D$ weights are distinct. The strict rearrangement inequality gives exactly one determinant term of highest weight. The ordinary Vandermonde is also nonzero. Specialization at $\gamma^q$ preserves nonvanishing eventually by the power-series argument above. A smaller fixed set can be completed to $D$ columns. This proves independence and justifies the definition by minors.

The primitive tuple in the $Z$ variables remains primitive, up to Laurent units, in the $X$ variables over $K$. Here is a direct proof. If a nonunit Laurent polynomial divided every entry, multiply that divisor over all independent inversions of variables. The product divides the $2^r$-th power of every entry. It is invariant, and so are the quotients. The invariant Laurent ring under these inversions is $K[Z_1,\ldots,Z_r]$, by grouping opposite powers one variable at a time. This contradicts primitivity in this ring, which persists on extending constants from $\mathbb Q$ to $K$ by the same product argument with field automorphisms.

Permutations of the $Z_i$ preserve the tuple up to a common constant, by symmetry of $P$ and uniqueness of the gcd. The maximum degree is therefore the same in each variable. After substitution of the $X_i$ the width in each variable is exactly $2m(E)$, since the highest and lowest powers come from the same leading coefficient.

At $\gamma^q$ the polynomial entries give an integral tuple up to a fixed denominator, and its projective class is rational by the one-dimensional kernel over $\mathbb Q$. At every archimedean place its largest modulus is at most $O_E(\exp(qm(E)H))$ with the polynomial and field fixed. Indeed one $Z_i$ has size at most $2e^{qH}$ and the others at most two. This bounds the absolute projective height by the same expression after allowing the fixed denominator. The primitive rational integer vector in this class has exactly that projective height as its maximum norm. This proves the upper estimate in (7).

For the lower estimate stabilize a sequence of shortest relations as in (2). Its row space $W$ contains the $D$ remainder rows since every actual relation at $\beta^q$ is divisible by the specialization of $P$. The rank is exactly $D$, so $b=1$ and the primitive minors just computed give $\mu=2m(E)$. Equation (2) gives the matching lower limit.

### The cost of skipping a position

The polynomial $\sum_{e\in E} A_e(Z)T^e$ is divisible by $P(X,T)$ in $\mathbb Q[Z_1,\ldots,Z_r,T]$ by monic division. Write the quotient as $U$. Degrees in each $Z_j$ add, so $m(E)\ge1$. For consecutive positions the coefficients of $P$ itself give $m(E)=1$.

Conversely if $m(E)=1$ then $U$ is independent of every $Z_j$. Its constant coefficient is nonzero since the first maximal minor is nonzero. If $U$ has positive degree $l$, the first $r+1$ and the last $r+1$ coefficients of $PU$ are all nonzero. At position $i\le r$ the summand $U(0) f_i$ has strictly highest total degree in $Z$, and the same reasoning applies from the other end by reciprocity. These two sets are disjoint for $l\ge1$, giving $D+2$ nonzero coefficients, impossible. Thus $U$ is constant and the positions are consecutive.

For one omitted position $j$ in $0,\ldots,D+1$ with $1\le j\le D$, the polynomial

~~~math
                         (f_j T-f_{j-1})P
~~~

vanishes in that position and has degree at most two in each $Z_i$. Its coefficient tuple is a polynomial multiple of the primitive tuple by the one-dimensional kernel and Gauss's lemma. Hence $m(E)\le2$, proving equality.


## Consequences in a prime cycle

Suppose $\beta$ is Salem of degree $D$ with $H<\ln 2$. Use $L_0=\lceil\log_2(2D)\rceil$, $w=8DL_0$, and $N=32qDL_0$ as in the [two-list problem](one-early-binary-collision-and-one-prime-stride-at-every-degree.md#two-lists-in-a-prime-cycle), now letting the prime stride $q$ grow for fixed $D$. Take any reduction $\beta\mapsto x$ at an $N$-bit prime $p$ with $`\mathop{\mathrm{ord}}_p x\ge N`$. Such reductions exist for every sufficiently large $q$ by the [degree-one argument](one-early-binary-collision-and-one-prime-stride-at-every-degree.md#realizing-the-bound). When (1) of that test is required, it holds in particular for $D$ large and $H\le\ln((1+\sqrt5)/2)$ by the same embedding estimate.

For a set $`E\subseteq\{0,\ldots,w-1\}`$ consider the list

~~~math
                   \big(2^j x^{qe}\big)_{e\in E,\ 0\le j\lt m}.
~~~

For any fixed $0<\epsilon<1$ and sufficiently large $q$, simultaneously at all such reductions, we obtain the following.

* If $|E|\le D$, all subsets have different sums for $m\ln2\le 3qH$.
* If $|E|=D+1$ and the positions are nonconsecutive, all subsets have different sums for $m\ln2\le (2-\epsilon)qH$.
* For consecutive $D+1$ positions a collision occurs by $m=\lceil(1+\epsilon)qH/\ln2\rceil$. For a single interior deletion from $D+2$ consecutive positions it occurs by $m=\lceil(2+\epsilon)qH/\ln2\rceil$.

Indeed a difference of subsets gives an integer polynomial $B$ supported on $E$ with coefficients of magnitude at most $2^m-1$, and conversely every such signed vector is a difference. If $B(\beta^q)$ is nonzero and $m\ln2\le3qH$, its log absolute norm is at most

~~~math
                   D\ln w + (3D+w)qH < \ln p .
~~~

Thus the zero tests agree exactly. Use (7) and the finiteness of the masks at fixed $D$. For $m\ln2\le3qH$, after shifting the consecutive list to start at zero, every nonzero difference of colliding subsets gives an integer multiple of the monic powered polynomial, so its coefficients can be read by dividing by the leading coefficient. Equation (6) on these coefficients also holds in the prime cycle for $0<t\le H$, since the integer sums have magnitude at most $(D+1)2^D e^{q(t+H)}<p/2$ eventually.

The same conclusion applies if we start with an early collision whose marked factor is the minimal polynomial of $\beta$. At the sharp degree decreases of the two-list test one can force the degree condition. Indeed fix $D$ with $h_D<h_{D-1}$ in that test. For sufficiently large prime strides every winning pair lifts to degree exactly $D$ and log measure $h_D$. The estimates (3)–(4) there give degree at most $D$ and log measure between $h_D$ and $h_D+O_D(1/q)$, with only finitely many possible factors of the early signed words. Thus whenever the minimizing factors at that degree are Salem polynomials, the conclusions hold for every winner at large stride.

The limit in the stride is taken **after fixing the degree**. There is no effective threshold here for the originally prescribed first prime above $D^2$. For variable degree the lower bound still depends on $H$. A proof that $H$ stays positive uniformly, even for the Salem factors alone, remains open.
