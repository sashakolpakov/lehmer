# A common root and the degree cost of a clique missing one target

Every connected component of the [mixed binary graph](a-single-missing-binary-residue-and-the-number-of-colors.md) comes from a single algebraic unit with exponent gcd one. The individual root indices determine a second cost on each edge. For a clique approaching the maximum size, this forces a little-oh bound on the gcd of the individual degrees. The proof uses a strict inequality for sets of integers with a penalty on their pairwise least common multiples.

## Statements

Use the hypotheses and the nonexceptional indices of the [single missing residue theorem](a-single-missing-binary-residue-and-the-number-of-colors.md#the-graph-and-a-sufficient-bound). Thus we suppose uniform growth fails, $n=2^j$, $p$ has $n$ bits, $S$ is the minimum log binary count at width $n$, $\rho=S/n\to0$ and $\kappa=(\ln 2)/\rho$. Use exactly its vertex set $\mathcal V_p$. At each vertex $x$ let $P_x$ be the minimal polynomial of its axis lift, $d_x=\deg P_x$ and $a_x$ the gcd of the positive exponents occurring in $P_x$. These integers are obtainable from the modular relation lattice. The full gcd of its minimizing rows at threshold $\ln\sqrt 2$ has exactly one nontorsion irreducible factor by the bounds in [the small square argument](a-single-missing-binary-residue-and-the-number-of-colors.md#a-small-square-with-controlled-determinant). This factor is $P_x$.

Write $[a,b]$ for the least common multiple. An edge in the original graph means that some residue is missed by the mixed binary array. All the fixed-target graphs in [the last section](a-single-missing-binary-residue-and-the-number-of-colors.md#one-fixed-target) are subgraphs.

**Theorem 1.** In each connected component one can invert selected vertices, replacing $x$ by $z_x=x^{\pm1}$, so that

~~~math
                 z_x^{a_x}=t,\qquad
                P_{z_x}(T)=P(T^{a_x}),\qquad d_x=d\,a_x              \tag{1}
~~~

for the same residue $t$ and monic irreducible unit polynomial $P$ of degree $d$ and exponent gcd one. Here the polynomial of an inverted lift is its monic reversal. The common log measure $H=\ln M(P)$ satisfies $H\sim\rho$. The roots can be lifted simultaneously so that the oriented power equations from the edges hold in the common field.

For an edge $x,y$ put

~~~math
      L=\frac{a_x+a_y}{\gcd(a_x,a_y)},\qquad
      D=d[a_x,a_y]=[d_x,d_y] .
~~~

Suppose the mixed array misses a residue with digits $0,\ldots,Q$, where $Q\ge1$. Then uniformly

~~~math
           \boxed{\displaystyle nLH+D\ln(nQ)\le(1+o(1))\ln p .}      \tag{2}
~~~

In particular this applies with $Q=1$ on every original edge and every edge for the single target $2^{-1}$. If $B=2^{j^2}$ and the pair fails all the cited rational target tests (9), it applies with $Q=B$. For the odd coefficient test take $Q=\lfloor(B-1)/2\rfloor$ by writing each coefficient as one plus twice a digit.

There is also a two-sided estimate for the cost of hitting $2^{-1}$. Let $b(x,y)$ be the least positive integer bound on the absolute values of **signed** integer coefficients giving that residue in the original array. Then

~~~math
        \boxed{\displaystyle
        \ln b(x,y)=\frac{\ln p-nLH}{D}+O(\ln n).}                     \tag{3}
~~~

**Theorem 2.** Let $\mathcal C$ be any clique of $(1-o(1))\kappa$ vertices, all of whose pairs miss a residue with digits $0,\ldots,Q$. Put $d_\star=\gcd_{x\in\mathcal C}d_x$. Then

~~~math
                  \boxed{\displaystyle
                 d_\star\kappa^2\ln(nQ)=o(n).}                           \tag{4}
~~~

More quantitatively, allow cliques of arbitrary positive size satisfying the same omission condition. For each fixed $b>0$ along any sequence with $d_\star\kappa^2\ln(nQ)\ge bn$,

~~~math
       \limsup \frac{|\mathcal C|}{\kappa}
           \le \big(1+5\cdot 10^{-8}\min(1,b/4)^4\big)^{-1}.
~~~

The bound (4) holds for the single target with $Q=1$ and gives $d_\star=o(n/(\kappa^2 j^2))$ for the simultaneous rational or odd tests. It leaves open the case of small common degree, which includes the cliques constructed in the cited theorem.

## One component and one field for any finite selection

On an edge the [field and height argument](a-single-missing-binary-residue-and-the-number-of-colors.md#from-a-missing-binary-value-to-a-short-relation) supplies units $\alpha,\beta$ reducing to the two residues in the same field $K$ of degree at most $n$. Their minimal polynomials are the two axis factors. For coprime nonzero signed $r,s$ it gives $\alpha^s=\zeta\beta^r$ with all prime divisors of the order of $\zeta$ below $j^{10}$. That root of unity reduces to one by the order restriction, and reduction on such roots is injective. Thus $\zeta=1$. Bézout gives a unit $\gamma\in K$ with

~~~math
              \alpha=\gamma^r,\qquad\beta=\gamma^s,\qquad
              K=\mathbb Q(\gamma).
~~~

By the same argument as in [the inverse pair proof](pointwise-uniform-mixed-binary-counts-outside-inverse-pairs.md#why-the-obstruction-reduces-to-an-inverse-pair), both $|r|$ and $|s|$ divide the exponent gcd $m$ of the minimal polynomial of $\gamma$. Indeed $H(\gamma)\ge h_n$, where $h_n$ is the least positive log measure through degree $n$. The individual log measures lie between $H(\gamma)$ and $(1+o(1))h_n$, using the degree bounds $[K:\mathbb Q(\alpha)]\le |r|$ and $[K:\mathbb Q(\beta)]\le|s|$. Apply the [integer height ratios (5)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#when-the-original-log-measure-is-less-than-twice-the-minimum) to $\gamma$. Consequently

~~~math
       a_x=m/|r|,\qquad a_y=m/|s|,\qquad
       [a_x,a_y]=m,\qquad [K:\mathbb Q]=[d_x,d_y].
~~~

In particular $x^{a_x}$ and $y^{a_y}$ agree up to inversion. These residues have order at least $p^{1/3}/n>2$ since $a_x\le d_x\le n$. Choose one of the two possible common signs in the component. It determines every vertex orientation uniquely. The oriented field identities on each edge now agree exactly after raising to the indices $a_x,a_y$, since opposite signs would give inverse residues. Taking minimal polynomials proves (1) along every path, by irreducibility of the polynomial obtained by removing the common exponent. An isolated vertex satisfies (1) directly. Inversion of a vertex reverses its axis lattice, so the factor for an inverse is indeed the reversal.

For any nonempty selection in this component put $A=\gcd a_x$ over the selection and $u_x=a_x/A$. Every prime factor of any $u_x$ is below $j^{10}$. In fact at primes above this cutoff all valuations of $a_x$ agree along edges since $|r|+|s|\le(1+o(1))\kappa\ll j^3$. Also the oriented multipliers generate the same subgroup in the prime field. This follows from their edge power equations and coprimality of $r,s$ to the orders. To check that $z_x^{u_x}$ is constant even for a disconnected selection, first take the gcd over the entire component. Writing $A_0$ for this gcd, raise each oriented edge equation to $\gcd(a_x,a_y)/A_0$ to get $z_x^{a_x/A_0}=z_y^{a_y/A_0}$. The ratio of the selected gcd to the component gcd is smooth through $j^{10}$, so powering by it is injective in the common subgroup. This gives the assertion for the selection.

Thus each oriented multiplier is the unique solution of $X^{u_x}=z$ in the subgroup of one common element $z$. In particular there are at most two original vertices with any given label $u_x$. Put $`U=\mathop{\mathrm{lcm}}_x u_x`$ and take the unique $U$-th root $w$ of $z$ there. For any root $\theta$ of $P$, every $T^q-\theta$ is irreducible over $\mathbb Q(\theta)$. Indeed if a root had relative degree $e<q$, its relative norm $\nu$ would satisfy $\nu^q=\theta^e$. A Bézout combination of $\nu,\theta$ gives an element of $\mathbb Q(\theta)$ whose $q$-th power is $\theta^{\gcd(e,q)}$. This nontorsion unit has log measure at most $H/2<h_n$, impossible. Taking $\xi^{AU}=\theta$ now gives minimal polynomial $P(T^{AU})$. It reduces at $w$ since $w^{AU}=t$. The powers $\xi^{U/u_x}$ lift all the oriented multipliers together. Here the common field can have degree much larger than $n$.

## The cost of representing a residue

On one edge invert coordinates as necessary to make $r,s$ positive. This rescales the array and keeps coverage unchanged. Write $w$ for the reduction of the edge lift $\gamma$, so the powers in the array have exponents $ri+sl$ in $w$. For any $1\le m\le n/j^{10}$ the interval

~~~math
            [rs(m+2),\ (n-1)L-rs(m+2)]
~~~

has length $N=nL-O(L+rs(m+2))$ in sites. Each exponent has at least $m$ representations by [the repeated interval calculation](a-short-power-equation-from-two-slow-binary-words-and-their-mixed-products.md#repeated-sites-give-pointwise-uniformity), since $r+s\ll j^3$. An omission implies that even the first $N$ powers with digits through $mQ$ fail to cover.

Take $T=\ln((mQ+1)/(128\ln(8N)))$. For $T\ge4$, the [logarithmic alphabet estimate (1)](a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md) gives lattice cost strictly below $\ln p$ at threshold $T$. As in the repeated interval calculation, the last pair of equal positive minimizing codimensions occurs at a width $l$ with codimension $k\le(\ln p)/T$ and $l\ge N-k$. Indeed after width $\lfloor(\ln p)/T\rfloor$ the codimensions are nonincreasing, and $N\ge (2-o(1))n$. The minimizing span there consists of the fitting multiples of a primitive polynomial $F$ of degree $k$ with $F(w)=0$.

Here $F$ contains the **whole** edge factor of degree $D$. To see this, embed the rows from the length-$`v`$ axis at $w^r$ in [the small square argument](a-single-missing-binary-residue-and-the-number-of-colors.md#a-small-square-with-controlled-determinant) by substituting $X^r$. These fit because $v=o(n)$ and $r\le L$, and lie in the minimizing span by the threshold and inclusion properties. Thus $F$ divides the substituted gcd. Its only nontorsion factor is the minimal polynomial of $\gamma$, because the substituted axis factor is that polynomial by the degree equality $[K:\mathbb Q(\alpha)]=r$. No cyclotomic factor can vanish at $w$ since its $r$-th power would give a cyclotomic factor at the original axis reducing to that multiplier. Such a factor is excluded in the cited argument. Hence $k\ge D$ and $\ln M(F)\ge H$. The volume lower bound on successive shifts yields

~~~math
       \ln p> kT+(l-k)H\ge NH+D(T-2H).                              \tag{5}
~~~

For $m=\lfloor n/j^{10}\rfloor$, we have $N=(1-o(1))nL$ and $T=\ln(nQ)-O(\ln j)$. This proves (2).

For (3), in the original signs the Laurent polynomial twice a representing array minus one cannot vanish at the unit $\gamma$, since one half is not an algebraic integer. Clearing negative exponents gives degree at most $(n-1)L$, since the original exponent interval includes zero. Its nonzero norm is divisible by $p$, so

~~~math
             \ln p\le (n-1)LH+D\ln(1+2n^2 b(x,y)).
~~~

For the upper bound use (5) with $m=1$ and $Q=b(x,y)-1$ if the resulting $T\ge4$. Indeed the target is missed with these nonnegative digits. Then $(nL-N)H=O(j^6)=o(D)$ by [the injective prefix bound (5)](a-single-missing-binary-residue-and-the-number-of-colors.md#a-small-square-with-controlled-determinant). This gives the desired upper bound. For smaller $b(x,y)$ we have $\ln b(x,y)=O(\ln j)$, and $\ln p-nLH\ge -o(D)$ by using (5) at $m=\lceil(\ln n)^2\rceil$, $Q=1$, where the endpoint loss is $O(j^8)=o(D)$. This also handles $b(x,y)=1$.

## An integer inequality with a least common multiple penalty

**Lemma.** For every $c>0$ put $\eta=10^{-7}\min(c,1)^4$. Then any set $\mathcal A$ of $m$ distinct positive integers, for all sufficiently large $m$, contains a distinct pair $a,b$ with

~~~math
          \boxed{\displaystyle
           \frac{a+b}{\gcd(a,b)}+\frac{c}{m}[a,b]>(2+\eta)m .}        \tag{6}
~~~

The coefficient $2$ cannot be increased by an absolute amount independent of $c$, as seen on $1,\ldots,m$. Ordinary reduction up to sign modulo a prime just below $2m$, after removing the common gcd, gives a lower bound $(2-o(1))m$ for the first term. The strict gain uses the distribution of labels close to multiples of $2m$.

Assume the lemma fails and take $0<c\le1$, decreasing it if necessary. Put $\lambda_0=2+\eta$. Along a sequence $m\to\infty$ all distinct pairs obey

~~~math
                a+b+(c/m)ab\le\lambda_0 m\gcd(a,b).                    \tag{7}
~~~

### Keeping the labels on the scale of their number

The probability measures assigning mass $1/m$ to each $a/m$ are tight. Indeed every $a$ is $O_c(m^2)$ by (7). In a block $X\le a<2X$ with $X/m$ large let $Y=cX^2/(3m^2)>1$ and $M$ be the number of labels. Every two have gcd at least $Y$. In particular distinct labels here differ by at least $Y$, since their difference is divisible by their gcd. Hence $M\le 1+X/Y$. Summing the resulting bound for $M/m$ on dyadic blocks $X\ge Rm$ up to $O_c(m^2)$ gives $O_c(1/R)+o(1)$ as required.

Keep also the residues of each label at all finite moduli, using the profinite integers $\widehat{\mathbb Z}$ with Haar probability $\sigma$. Pass to a weak limit of the empirical measures of $(a/m,a)$ on $[0,\infty)\times\widehat{\mathbb Z}$. This is a probability measure with density $0\le f(x,u)\le1$ relative to $`dx\,d\sigma(u)`$, by counting all integers in an interval and a residue class. Write $`F(x)=\int f(x,u)\,d\sigma(u)`$.

For two independent draws $(x,u),(y,v)$ from the limit, almost surely

~~~math
             \gcd(u,v)\ge (x+y+cxy)/\lambda_0 ,                              \tag{8}
~~~

where the gcd denotes the supremum of positive integers dividing both. Indeed on any bounded interval of scaled labels the probability of a common divisor above $R$ for two original draws is $O(1/R)$, by summing the squares of the counts of multiples divided by $m^2$. For any integer $k$ and fixed positive margin, in the region $x+y+cxy>\lambda_0 k+\text{margin}$, (7) requires some common divisor greater than $k$ apart from identical draws. Test divisors up through $R$, which are clopen conditions, pass to the limit in the open set where all those tests fail, then let $R$ increase and the margin decrease. This proves (8).

### Packing the residue sets

We record a useful consequence. If measurable sets $E,F\subset\widehat{\mathbb Z}$ satisfy $\gcd(u,v)>k$ for almost all pairs in $E\times F$, then

~~~math
            \sigma(E\cap(F+h))=0\qquad(0<|h|\le k,\quad h\in\mathbb Z).
~~~

Otherwise for arbitrarily large $r$ there would be a residue class modulo $r!$ on which $E$ has relative measure above $3/4$ and $F$ has that relative measure on the class shifted by $-h$. This follows by approximation of the positive-measure intersection by unions of such classes. For independent Haar draws in these two classes the common prime powers at primes up to $r$ divide $h$, once $r!$ contains sufficiently high powers of the prime divisors of $h$. The probability of any common prime above $r$ is at most $\sum_{l>r}l^{-2}$. A positive proportion of pairs would therefore lie in $E\times F$ and have gcd at most $k$.

In particular let $E_i$ be sets for integers $i\ge0$ with almost every cross gcd on $E_i\times E_l$ greater than $i+l$, including $i=l$. Put $C_i=\bigcup_{l\ge i}E_l$. Then the sets $C_{|h|}+h$ for $h\in\mathbb Z$ are pairwise disjoint up to null sets by the preceding observation, since $|h-h'|\le|h|+|h'|$. Hence

~~~math
                 \sigma(C_0)+2\sum_{i\ge1}\sigma(C_i)\le1.            \tag{9}
~~~

### Folding near multiples of twice the set size

For $\lambda>0$ take the distance of a scaled label to $\lambda\mathbb Z$. Its limiting density on $(0,\lambda/2)$ is

~~~math
        F_\lambda(x)=F(x)+\sum_{i\ge1}
                          \big(F(i\lambda-x)+F(i\lambda+x)\big).
~~~

For $\lambda=\lambda_0-\delta$ with $0\le\delta<1/4$ we have, writing $A=4/c$,

~~~math
            F_\lambda(x)\le1\quad\text{a.e. for }
                               A\delta\lt x<\lambda/2 .                 \tag{10}
~~~

Indeed choose primes $q$ with $q/m\to\lambda$ by the prime number theorem. Two labels colliding up to sign modulo $q$ at a nonzero residue have $(a+b)/\gcd(a,b)\ge q$ since their gcd is coprime to $q$. Thus (7) gives

~~~math
               1+\frac{c\min(a,b)}{2m}
                   \le 1+\frac{cab}{m(a+b)}
                   \le\frac{\lambda_0 m}{q}.
~~~

Their common distance to $q\mathbb Z$ divided by $m$ is at most $\min(a,b)/m$. On every compact subinterval of the range in (10) each possible distance therefore occurs at most once eventually, and these distances are spaced by at least $1/m$. The folded measures converge by tightness and uniform convergence of the distance maps on compact intervals. This proves (10). In particular $F_{\lambda_0}\le1$ almost everywhere on $(0,\lambda_0/2)$ and the deficit has integral $\eta/2$.

For $0<x<U=c/8$ use the vector

~~~math
     V(x)=\big(F(x),F(\lambda_0-x),F(\lambda_0+x),
                            F(2\lambda_0-x),F(2\lambda_0+x),\ldots\big).
~~~

We prove that there is a nonnegative constant vector $b=(b_0,b_1,b_1,b_2,b_2,\ldots)$ with

~~~math
           \|b\|_1\le1,\qquad
           \int_0^U\|V(x)-b\|_1\,dx\le 19\eta/c.                     \tag{11}
~~~

Take any interval $I=(u,v)\subset(0,U)$ with $0<u<v<(1+c/2)u$. Use the sets of positions $I_0=I$ and $I_i=(i\lambda_0-I)\cup(i\lambda_0+I)$ for $i\ge1$. Let $E_i$ be the set of profinite residues $w$ with $`\int_{I_i}f(x,w)\,dx>0`$. For $x\in I_i$, $y\in I_l$ we have

~~~math
                    x+y+cxy>\lambda_0(i+l).
~~~

For $i,l\ge1$ the loss $2v$ is smaller than $cil$. For $i=0$, $l\ge1$ the loss $v-u$ is smaller than $cul$. Thus (8) and integration give the hypotheses of (9). The vector $b_I$ of the measures of the $E_i$, duplicating each one with $i\ge1$, dominates $V(x)$ coordinatewise almost everywhere on $I$, and has norm at most one by (9). In particular

~~~math
       \int_I\|V(x)-b_I\|_1\,dx\le
                \Delta_I=\int_I (1-F_{\lambda_0}(x))\,dx .
~~~

Take $r=1+c/8$ and $J_l=(Ur^{-l-2},Ur^{-l})$ for $l\ge0$. These intervals qualify since $r^2<1+c/2$. They cover $(0,U)$ with multiplicity two at most. Hence $\sum_l\Delta_{J_l}\le\eta$. The overlap of consecutive intervals gives

~~~math
     Ur^{-l-2}(r-1)\|b_{J_l}-b_{J_{l+1}}\|_1
                    \le\Delta_{J_l}+\Delta_{J_{l+1}} .
~~~

Choose $b=b_{J_0}$. For each $x$ use the first interval containing it and telescope back to $b$. The difference with index $l$ is charged on a set of length at most $Ur^{-l-1}$. Integrating gives at most $\eta(1+2r/(r-1))\le 19\eta/c$, proving (11).

Finally put $K=\lceil512/c^2\rceil$, $\delta=U/(K+A)$ and $\lambda=\lambda_0-\delta$. We have $\delta\ge c^3/4136$. On $0<x<A\delta$ the first $K$ pairs of branches of $F_\lambda$ read the two sides of $i\lambda_0$ at distances at most $(K+A)\delta=U$. For each $i$ the two intervals traced by $i\lambda\pm x$ are disjoint. The approximating constant $b_i$ is the same on both sides of $i\lambda_0$. Thus (11) gives

~~~math
    \int_0^{A\delta}\left(F(x)+
            \sum_{i=1}^K\big(F(i\lambda-x)+F(i\lambda+x)\big)\right)dx
                   \le A\delta+19\eta/c .
~~~

For the tail take dyadic blocks $R\le i<2R$ starting with $R=K+1$. All positions $i\lambda\pm x$ in such a block exceed $R$. The union of their profinite residue sets, defined by positive integral as above, has almost every internal gcd greater than $cR^2/3$ by (8). Its measure is therefore at most $3/(cR^2)$ by disjointness of its translates by nonnegative integers below $cR^2/3$. Multiplying by the $2R$ intervals of length $A\delta$ and summing gives a total tail integral at most $12A\delta/(cK)\le 3\delta/32$. Together with (10) this gives

~~~math
                  1=\int_0^{\lambda/2}F_\lambda(x)\,dx
                    \le 1+\eta/2-\delta/2+19\eta/c+3\delta/32<1.
~~~

This contradiction proves (6).

## The common degree in a near-maximal clique

In a clique $\mathcal C$ use the labels $u_x=a_x/\gcd_{y\in\mathcal C}a_y$ of (1). Then $d_x=d_\star u_x$. There are at least $|\mathcal C|/2$ distinct labels, since there are at most two orientations at each label. For a distinct pair $a,b$ of labels, (2), $H\sim\rho$ and $\ln p\sim n\ln2$ give

~~~math
           \frac{a+b}{\gcd(a,b)}
               +\frac{d_\star\ln(nQ)}{nH}[a,b]\le (1+o(1))\kappa .
~~~

Take $m=\lceil|\mathcal C|/2\rceil$ distinct labels. To check the quantitative assertion use $b_0>0$ for its parameter $b$ and assume $m\ge\kappa/4$, since smaller cliques already suffice. Then

~~~math
       \frac{m d_\star\ln(nQ)}{nH}\ge\frac{b_0}{4\kappa H}
                            \ge b_0/4
~~~

eventually since $\kappa H\to\ln 2$. Apply (6) at $c=b_0/4$ and use $|\mathcal C|\le 2m$. This gives the stated upper bound and proves (4) by contradiction.

In particular, a proposed proportional saving on clique size only needs to treat the case (4) in a sequence approaching equality. The common degree can in principle be much smaller than this upper bound. The argument does not exclude such sequences or establish a positive uniform binary growth rate.
