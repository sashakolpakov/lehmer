# A short power equation from two slow binary words and their mixed products

At any prime, a slow multiplier has only polylogarithmically many slow partners for which the binary array of mixed products can lose a fixed fraction of the available log count. We give a power equation for every such partner. We also prove exact coverage with a logarithmic alphabet outside the same list. There is no exceptional set of primes.

The proof first finds a joint lift to one number field. Four translates of one basis charge the **sum** of the two heights to the log count of the mixed array. A height inequality for two independent numbers forces multiplicative dependence. The degree of the cyclotomic part then bounds the order of the possible twist.

## A bound in a single prime field

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and let $x,z\in\mathbb F_p^\times$ both have order at least $n$. Define

~~~math
 \begin{aligned}
   S_n(x)&=\ln\#\left\{\sum_{i\lt n} c_i x^i:c_i\in\{0,1\}\right\},&
   \rho&=\max\{S_n(x),S_n(z)\}/n,
   \\ W&=\sum_{i,j\lt n} C_{ij}x^i z^j,&
   A&=-\ln\max_{b\in\mathbb F_p}\Pr(W=b).
 \end{aligned}
~~~

Indices start at zero and the $C_{ij}$ are independent fair bits. The array gives independent choices at the products of two powers, even when products repeat. Write

~~~math
     T=\ln(1/\rho),\qquad \epsilon=\frac{1+\ln\ln T}{T},\qquad
     K_n=\left(\frac{\ln(2n)}{\ln\ln(5n)}\right)^3 .
~~~

Use small enough $\rho$ that these parameters are positive. Let $h_n$ be the smallest positive log Mahler measure of an algebraic unit of degree at most $n$.

**Theorem 1.** For sufficiently small $\rho$, with absolute constants, either

~~~math
    \boxed{\begin{aligned}
       A&\ge(1-C\epsilon)\ln p,
        \\ \left\{\sum_{i,j\lt n} c_{ij}x^i z^j:
              c_{ij}\in\{0,\ldots,\lceil C\ln(2n)\rceil\}\right\}
            &=\mathbb F_p ,
    \end{aligned}}                                                   \tag{1}
~~~

or there exist coprime nonzero signed integers $r,s$ and an integer $g\ge1$ with

~~~math
   \boxed{\begin{aligned}
       x^{gs}&=z^{gr},&
        \varphi(g)(|r|+|s|)&\ll K_n,
       \\ (1-C\epsilon)n h_n(|r|+|s|)&\le A .
   \end{aligned}}                                                    \tag{2}
~~~

In particular the first alternative gives at least $p^{1-C\epsilon}$ distinct binary readings. For each fixed $x$, at most $O(K_n^3)$ residues $z$ satisfy the power condition and totient bound in (2). These estimates are unconditional.

For comparison the [additive separation theorem](additive-separation-of-small-binary-readings-at-one-prime.md) studies independent words added across several multipliers outside exceptional primes. Here the products of powers fill a square of sites. The two multipliers are allowed to be roots of the very same element.

## The lattice cost of a square of sites

For any list of sites $I$ let $\Lambda_I$ be the integer relations on its entries and set

~~~math
    B_t(I)=\min_{M\subseteq\Lambda_I}
                ((|I|-\mathop{\mathrm{rank}} M)t+\ln\det M) .
~~~

Minimize over sublattices, using covolume in the span and the greatest-rank minimizer at ties. Put $\lambda=\ln\sqrt2$, $`F_w=\{0,\ldots,w-1\}^2`$, $B(w)=B_\lambda(F_w)$ and $B=B(n)$. The full kernel has determinant $p$, so $B(w)\le\ln p$. Let $k_w$ be the codimension of the chosen minimizer $M_w$ at $\lambda$.

We need

~~~math
       k_w\ll(\ln p)/T\quad(n/2\le w\le n),\qquad
                       A\ge(1-O(\epsilon)) B.                         \tag{3}
~~~

Here is the adaptation of the [random mask argument (4)–(10)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#integrating-the-deletion-estimate). Its only use of a single word in those estimates is to obtain full activity at small positive thresholds. In the square one can do this in each row.

Specifically, at length $l=\lfloor w/2\rfloor$ on the powers of $x$, the cost at $\lambda$ is at most $48S_n(x)$ by the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). Thus for $300\rho\le t\le\sqrt\rho$, $lt>48n\rho$ eventually, and the chosen minimizer on this interval of sites is nonzero. Both end sites are active, meaning some row has nonzero coefficient there. If the first site were unused, shifting the lattice one place left would put it into the same minimizer by the [variational inequalities](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#one-polynomial-at-consecutive-widths), contradicting the least active index. The other end works by shifting right. Translation into any length-$`l`$ segment of any row of the square carries the chosen lattice into the square's minimizer at $t$, since all entries are multiplied by the same nonzero scalar. These end sites cover the square.

The active rank bound (4) of the random mask argument now gives codimension $O(B(w)/T)$ at each such $t$ since $\ln(1/(1-e^{-2t}))\gg T$. By nesting and concavity this also bounds $k_w$ and $B(w)-B_t(F_w)$. This proves the first part of (3).

For precision in the second part take $t_j=4^{-j}\sqrt\rho$ through the last $J$ with $t_J\ge300\rho$, so $J\asymp T$. Retain each site of $F_n$ independently with probability $e^{-a}$ to give $I_a$, and put $f_j(a)=B-\mathbb E B_{t_j}(I_a)$. The proof of the deletion inequality (6) in the cited argument applies to arbitrary lists. At $t\le\sqrt\rho$ its active coordinates at threshold $t/2$ cost $O(B/T)$ in total by the trace bound (4) there, since $\ln(1/(1-e^{-t}))\gg T$. The remaining coordinates cost at most $2(B_t(I)-B_{t/4}(I))$ by integration of the inactive count as in that argument. Consequently

~~~math
       f_j'(a)\le CB/T+2(f_{j+1}(a)-f_j(a)),\qquad
                 f_j(0)\ll B/T\quad(j\lt J).
~~~

The Poisson tail comparison there using $f_J\le B$ gives $f_0(a)\ll B(1+a)/T$. Concavity therefore gives expected codimension at $\lambda$ of $O(B(1+a)/T)$ on $I_a$. Color the full square independently in $q=\lceil C_1\ln T\rceil$ colors. Each class is distributed as $I_{\ln q}$. Apply the arbitrary-list Gaussian bound (9) there to each class and then Hölder as in (10), giving

~~~math
   A\ge B\left(1-O\left(\frac{1+\ln q}T+e^{-c q}\right)\right).
~~~

Taking $C_1$ large proves (3).

If $B=\ln p$, the [logarithmic alphabet bound (1)](a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound) at $t=\sqrt2$ and $n^2$ sites supplies the exact coverage in (1). Thus we may assume $B<\ln p$.

## A finite algebra for both shifts

First obtain two univariate polynomials. At each width $v$ in $[n/4,n/3]$ the cost on the ordinary powers of $x$ at $\lambda$ is at most $48n\rho<\ln p$. Its greatest-rank minimizing lattice thus has codimension between one and $48n\rho/\lambda$. These codimensions are nonincreasing, since the spans are nonzero and padding and shifting increase dimension by at least one. There are consecutive equal codimensions for small enough $\rho$.

At such a width $v$ the [consecutive width argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) identifies the lattice with the integer span of all fitting shifts of a primitive polynomial $P(X)$ of degree equal to the codimension, of positive leading coefficient and nonzero constant term. In particular $P(x)=0$. Orthogonalizing the shifts in coefficient space, each successive length is at least the Mahler measure $M(P)$ by Jensen and Parseval applied to $P$ times a monic polynomial. Thus

~~~math
              (v-\deg P)\ln M(P)\le48 n\rho .
~~~

In particular $\ln M(P)\ll\rho$ and $P$ is monic with unit constant term. The same construction gives $Q(Z)$ for $z$. If a root of $P$ reducing to $x$ had finite order, its first $v$ powers would be distinct roots of unity since the order of $x$ is at least $n$. Then the [cycle estimate (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) gives a log determinant greater than $(v-\deg P)(\ln2)/3$, impossible. The same exclusion holds for $Q$.

Put

~~~math
       R=\mathbb Z[X,Z]/(P(X),Q(Z)),\qquad R_{\mathbb Q}=R\otimes\mathbb Q .
~~~

For $w\ge n/2$, polynomials supported on $F_w$ map onto $R$. The integral kernel of this map is spanned by fitting translates of $P$ and $Q$, by monic division. Every one of these translates lies in $M_w$ by the two univariate descriptions and isometric inclusion.

Let $J_w$ be the image of the rational span of $M_w$ in $R_{\mathbb Q}$. Its codimension is $k_w$. Furthermore

~~~math
                       J_w+XJ_w+ZJ_w\subseteq J_{w+1}
~~~

by elementary shifts. We have $B(w)\le B<\ln p$ by monotonicity under adding sites, so $k_w\ge1$. By (3) these nonincreasing codimensions coincide at some $w,w+1$ with $w\ge n-O(n/T)$. Thus $J_w$ is an ideal of $R_{\mathbb Q}$. Set

~~~math
              O=R/(J_w\cap R),\qquad k=k_w .
~~~

This ring is free of rank $k$ over $\mathbb Z$. Evaluation at $(x,z)$ descends to $O$. Indeed $M_w$ is primitive in the modular relation lattice, and its saturation index in the full integer space divides $p$ and is at most $\det M_w<p$. Hence it is saturated. Every element of $J_w\cap R$ lifts to an integral vector in that span, by surjectivity and the kernel inclusion. Thus it reduces to zero.

There is a field quotient $K$ of $O\otimes\mathbb Q$ such that the map to $\mathbb F_p$ factors through the image of $O$ in $K$. To see this take a composition series of the rational algebra as a module over itself. Each simple quotient is a field quotient, with annihilator a maximal ideal. The product of those annihilators kills the entire module. Their contractions to $O$ therefore have product zero, so some one contraction lies in the kernel of evaluation to the field $\mathbb F_p$.

Write $\alpha,\beta$ for the images of $X,Z$ in $K$. We have

~~~math
    K=\mathbb Q(\alpha,\beta),\quad D=[K:\mathbb Q]\le k,\qquad
    \mathbb Z[\alpha,\beta]\longrightarrow\mathbb F_p,\quad
                           \alpha\mapsto x,\quad\beta\mapsto z.
~~~

These are nontorsion units by the properties of $P,Q$. Their log Mahler measures are both $O(\rho)$.

## The determinant from four corners of the array

Let $U,V$ be the commuting integral matrices for multiplication by $X,Z$ in a fixed integral basis of $O$. Form the $k$ by $w^2$ matrix $M$ whose columns are the images of the monomials in $F_w$. It maps onto $\mathbb Z^k$ with kernel $M_w$, so

~~~math
                        \det M_w=\sqrt{\det(MM^{\mathsf T})}.
~~~

For example, complete an integral basis of the kernel by lifts of the standard basis. Their projections off the kernel have covolume $1/\det M_w$ and are taken to the standard basis with Jacobian $\sqrt{\det(MM^{\mathsf T})}$.

Among the monomials of total degree at most $k-1$ choose $k$ independent columns forming a matrix $B_0$. Such columns exist as the spans by total degree increase strictly until invariant under both generators, starting with dimension one. Put $L=w-k$. Since $k=O(n/T)$, the following four blocks are disjoint parts of $M$,

~~~math
              B_0,\qquad U^L B_0,\qquad V^L B_0,\qquad U^L V^L B_0 .
~~~

For any positive definite matrix $G$ and any square matrix $W$ of the same size,

~~~math
    \frac{\det(G+WGW^\ast)}{\det G}
                  \ge\prod_{\lambda'\in\mathop{\mathrm{Spec}}(W)}
                                  (1+|\lambda'|^2),
~~~

counting eigenvalues with multiplicity. Conjugate $W$ by $G^{-1/2}$ and use unitary triangularization. In the expansion of the resulting determinant as a sum of squares of absolute minors including the empty minor, the principal minors alone give the product.

Start from $G=B_0B_0^{\mathsf T}$, of determinant at least one. Apply this inequality first with $U^L$, then to the new matrix with $V^L$. The four resulting terms sum to a matrix bounded above by $MM^{\mathsf T}$. The spectra of $U,V$ include the spectra of multiplication by $\alpha,\beta$ on the quotient field $K$. With $h$ the absolute logarithmic Weil height, this proves

~~~math
       \boxed{\displaystyle
              B\ge\ln\det M_w\ge L D(h(\alpha)+h(\beta)),
                   \qquad L\ge n-O(n/T).}                            \tag{4}
~~~

In particular both $D h(\alpha)$ and $D h(\beta)$ are bounded by an absolute constant. This uses the joint field degree, even when the individual algebraic degrees are smaller.

## The power relation and the number of partners

If $\alpha,\beta$ were multiplicatively independent, [Pontreau, Corollaire I.1](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=3) applied to the transposition of these two coordinates would give

~~~math
                D h(\alpha)h(\beta)\gg(\ln(3D))^{-26}.
~~~

But (4) bounds the left side by $O(1/D)$. Consequently $D$ would be bounded. The nontorsion unit $\alpha$ of log measure $O(\rho)$ excludes this for sufficiently small $\rho$, by finiteness in bounded degree and bounded measure.

Modulo roots of unity the subgroup generated by $\alpha,\beta$ is therefore infinite cyclic. Choose a generator represented by $\gamma=\alpha^a\beta^b$ with integers $a,b$. There are coprime nonzero signed integers $r,s$ such that the respective images are $\gamma^r$ and $\gamma^s$ modulo torsion and $ar+bs=1$. Put $\zeta=\alpha^s/\beta^r$, of finite order $g$. Then

~~~math
         \alpha=\gamma^r\zeta^b,\qquad
         \beta=\gamma^s\zeta^{-a},\qquad K=\mathbb Q(\gamma,\zeta).
~~~

The relation reduces at our prime since inverses of these units lie in the same order. We have $h(\alpha)+h(\beta)=(|r|+|s|)h(\gamma)$ and $D h(\gamma)\ge\ln M(\gamma)\ge h_n$ since $D\le n$. Applying (3) and (4) gives the last inequality in (2).

To retain $g$, set $e=[\mathbb Q^{\rm ab}(\gamma):\mathbb Q^{\rm ab}]$. The [relative height bound (1)](abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) gives $e h(\gamma)\gg1/K_n$ since $e\le n$ and $\ln M(\gamma)\le D h(\gamma)\le1$ by (4) for small enough $\rho$. Also $D\ge e\varphi(g)$ by extension from $\mathbb Q(\zeta)$ to the abelian closure. This gives the totient bound in (2).

Finally fix $x$. For each $g$ there are $O((K_n/\varphi(g))^2)$ choices of the two exponents and for each choice at most $g|r|$ possible partners. The total is

~~~math
                   O\left(K_n^3\sum_{g\ge1}
                                    \frac{g}{\varphi(g)^3}\right)
                           =O(K_n^3).
~~~

Indeed $g/\varphi(g)\ll\sqrt{\ln(2g)}$ follows by bounding the $`l`$th distinct prime divisor below by $2l-1$ for $l\ge2$ and using at most $\log_2g$ prime factors. This proves Theorem 1.

## A sharp transition for binary products on a family of roots

For this section take $n=2^j$, $S$ the absolute minimum of $S_n$ over all $n$-bit primes and all multipliers of order at least $n$, and $\kappa=n(\ln2)/S$. Put $R=\lfloor\exp(j/(\ln j)^2)\rfloor$.

**Theorem 2.** If uniform growth fails, on a set of indices $j$ of natural density one there are $2^{n-o(n)}$ primes of $n$ bits with the following property. There is a single $y$ of order greater than $p^{1/3}$ coprime to $R!$. Let $x_r$ be the unique $`r`$th root of $y$ in $\langle y\rangle$ for $1\le r\le R$. Simultaneously for all $r,s\le R$, with $W_{r,s}$ denoting the binary array at $x_r,x_s$, put

~~~math
                  b_{r,s}=\frac{r+s}{\gcd(r,s)} .
~~~

Then $S_n(x_r)\sim S$ for every $r$, and

~~~math
   \boxed{\begin{aligned}
     -\ln\max_a\Pr(W_{r,s}=a)
        &=(1+o(1))\min\{b_{r,s}S,\ln p\},
       \\ \ln|\mathop{\mathrm{supp}} W_{r,s}|
        &=(1+o(1))\min\{b_{r,s}S,\ln p\}.
   \end{aligned}}                                                     \tag{5}
~~~

For every fixed $\delta>0$, if $b_{r,s}\ge(1+\delta)\kappa$ then

~~~math
       \boxed{\displaystyle
             \max_a|p\Pr(W_{r,s}=a)-1|\le e^{-c(\ln n)^2}.}           \tag{6}
~~~

Thus above this transition even the original binary choices cover the entire field. Below $(1-\delta)\kappa$ a power of $p$ is lost in the support.

Use the [array of roots and its construction](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#choosing-a-degree-below-the-bit-length). It gives a nontorsion unit $\theta$ reducing to $y$ with degree $d_0$, log measure $H$, and

~~~math
           H\sim h_n\sim S/n,\qquad
           d_0 R^a=o(n)\quad\text{for every fixed }a,\qquad
           \kappa\ll j^3 .
~~~

Here and below we may replace $o(n)$ in the middle bound by $o(S)$ by increasing $a$. The construction gives $S_n(x_r)\sim S$ and irreducibility of $T^m-\theta$ over $\mathbb Q(\theta)$ for all positive $m$.

Set $g_0=\gcd(r,s)$, $r'=r/g_0$, $s'=s/g_0$, $`D=\mathop{\mathrm{lcm}}(r,s)`$. In the subgroup of $y$ take $u^D=y$. Then $u^{s'}=x_r$ and $u^{r'}=x_s$. The same powers of an algebraic $`D`$th root of $\theta$ lift the two multipliers together by the irreducibility just noted. That root has degree $D d_0$ and log measure $H$. Every array value is a polynomial in it of degree at most $(n-1)b_{r,s}$ with sum of absolute coefficients at most $n^2$. Hence embedding boxes give

~~~math
           \ln|\mathop{\mathrm{supp}} W_{r,s}|
                \le n b_{r,s} H+D d_0\ln(4n^2).
~~~

This applies also to digits bounded by any fixed power of $n$, with an adjusted constant inside the log estimate.

For the lower bound apply Theorem 1. If (2) holds with exponents $a,b$ in place of $r,s$, then $x_r^{gb}=x_s^{ga}$. Raising to $rs$ gives $y^{g(bs-ar)}=1$. The exponent is $p^{o(1)}$ in magnitude, since $r,s\le R$ and (2) implies $g\ll K_n^2$. Thus $bs=ar$, forcing $|a|+|b|=b_{r,s}$. The last inequality of (2) now suffices. In case (1) the lower bound holds directly. This proves (5).

### Repeated sites give pointwise uniformity

Write $L=b_{r,s}$ and $m=\lceil(\ln n)^2\rceil$. Each mixed site is $u^{s'i+r'j}$. Every integer in

~~~math
         [\,r's'(m+2),\ L(n-1)-r's'(m+2)\,]
~~~

has at least $m$ representations of this form in the index square. Indeed the allowable real interval for $i$ at exponent $a$ is
$[0,n-1]\cap[(a-r'(n-1))/s',a/s']$. Its length is the minimum of $n-1$, $r'(n-1)/s'$, $a/s'$ and $(L(n-1)-a)/s'$. Each is at least $m r'$ for large $n$, and $i$ is restricted to just one residue class modulo $r'$. The length $N$ of the integer interval therefore satisfies $N=(1-o(1))Ln$ uniformly. When $L\ge(1+\delta)\kappa$ we have

~~~math
                            N h_n>\ln p.                              \tag{7}
~~~

On the first $N$ powers of $u$ the lattice cost at threshold $t=4$ equals $\ln p$. Suppose otherwise. The codimensions on all shorter widths are positive and at most $k_0=\lfloor(\ln p)/4\rfloor$. After width $k_0$ they are nonincreasing, since the minimizing spans are nonzero. Thus some consecutive codimensions coincide at $w,w+1$ with $w\ge N-k_0-1$, since $N/n\to\infty$. The same consecutive width argument as above gives a primitive polynomial $P$ of degree $k\le k_0$ vanishing at $u$ modulo $p$, all of whose fitting shifts span that minimizer. More precisely take the **last** equal pair. Then $N-w\le k$ since all later steps strictly decrease the codimension, which remains positive.

The irreducible factor of $P$ vanishing at $u$ is a nontorsion unit polynomial. Indeed the univariate polynomial constructed for $x_r$ at length at most $n/3$ in the proof of Theorem 1, after substituting $X^{s'}$, belongs to that minimizing span. Its length fits at $w$ and its rows are carried in by the isometric map to the stride-$`s'`$ sites at the higher threshold. Thus $P$ divides this substituted polynomial. Any reducing root is a unit whose $`s'`$th power is a root of the original polynomial reducing to $x_r$, hence nontorsion. The determinant lower bound on the shifts gives

~~~math
            \ln p> (w-k)\ln M(P)+4k
                             \ge (N-2k)h_n+4k\ge N h_n ,
~~~

contradicting (7).

Consequently the greatest-rank minimizer on $N$ sites at $t=4$ is the full kernel $\Lambda$. Every rank-$`l`$ orthogonal quotient has determinant at most $e^{4l}$ by comparison with its kernel. Thus $e^4\Lambda^\vee$ is weakly stable, meaning all its sublattices have determinant at least one. Put $v=(1,u,\ldots,u^{N-1})$ with integer representatives. For each nonzero frequency the first $m$ copies of the interval found above contribute an absolute Fourier factor at most

~~~math
          \prod_{a\lt N}|\cos(\pi b u^a/p)|^m
           \le \exp\left(-c m\,\mathop{\mathrm{dist}}(b v/p,\mathbb Z^N)^2\right)
~~~

after reindexing the frequency $b$ by the interval's initial power. All remaining factors have modulus at most one. The closest representatives are distinct nonzero points of $\Lambda^\vee$ since their first coordinates are distinct modulo one. The [stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) therefore bounds the sum over nonzero frequencies by

~~~math
              (1-e^{-c_1m})^{-N}-1\le e^{-c_2(\ln n)^2}
~~~

because $N\le 2nR$. Fourier inversion proves (6).

## Clique and coloring numbers at a prime

Here is a finite consequence with matching upper and lower bounds. Still use $n=2^j$, $S$ and $\kappa$ as in Theorem 2. Fix $0<\delta<1$. At each prime of $n$ bits take the graph with vertices

~~~math
   \mathcal V_p=\{x:\ \mathop{\mathrm{ord}}_p x>p^{1/3},
       \ \gcd(\mathop{\mathrm{ord}}_p x,\lfloor(\ln n)^{10}\rfloor!)=1,
                               \ S_n(x)\le 11S/10\}.
~~~

Join **distinct** vertices $x,z$ when

~~~math
                     |\mathop{\mathrm{supp}} W(x,z)|\le p^{1-\delta}.
~~~

One may instead use the larger edge set defined by $A(x,z)\le(1-\delta)\ln p$. Write $\omega_p$ for the largest size of a clique and $\chi_p$ for the least number of colors needed for adjacent vertices to have different colors. Use zero for the empty graph.

**Theorem 3.** If uniform growth fails then on a set of $j$ of natural density one, for either choice of edges,

~~~math
       \boxed{\displaystyle
           \max_p\omega_p\sim\max_p\chi_p\sim (1-\delta)\kappa .}       \tag{8}
~~~

The lower estimate holds at $2^{n-o(n)}$ primes, and the upper estimate holds simultaneously at all primes of those bit lengths.

For the lower bound use the roots in Theorem 2 and their inverses. All these multipliers are distinct because the order of $y$ exceeds $2R$. Inversion preserves the count on an ordinary word and the count on a mixed array, by reversing the corresponding index and rescaling. Fix $0<\delta'<1-\delta$. Use all $x_r$ and $x_r^{-1}$ with

~~~math
                     1\le r\le (1-\delta-\delta')\kappa/2 .
~~~

They belong to $\mathcal V_p$ since $\kappa\ll j^3$ and $R$ exceeds any fixed power of $j$. Every pair is an edge by (5), since $b_{r,s}\le r+s$. Letting $\delta'$ decrease to zero proves the lower estimate.

### A height at each vertex independent of the edge

For the upper bound use the same indices $j$, so $h_n\sim S/n\to0$. On an edge Theorem 1 must give (2), as $\epsilon\to0$ uniformly. In particular

~~~math
                   |r|+|s|\le L=(1-\delta+o(1))\kappa .               \tag{9}
~~~

Take the error in $L$ uniform over all edges and primes. The order restriction removes the torsion factor in (2). Indeed $g\ll K_n^2<(\ln n)^{10}$ eventually and $x^s/z^r$ has order dividing both $g$ and the lcm of the orders of $x,z$. Hence $x^s=z^r$.

The constructions for different edges at $x$ might use different fields. Nevertheless the absolute height $a_x=h(\alpha)$ in (4) is determined by $x$ alone. To see this take $v=\lfloor 4n/5\rfloor$, and use the primitive gcd $G_x$ of the greatest-rank minimizing rows on $1,x,\ldots,x^{v-1}$ at threshold $\lambda$. The [weighted lift and initial bound (2)](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#the-available-determinant-at-the-full-length) give

~~~math
            \ln M(G_x)\le S_v(x)/v\le 11 S/(10v)<2h_n.
~~~

Its hypotheses hold by small rate and order at least $v$, taking the integer parameter $\lceil v(\ln2)/S_v(x)\rceil-1$. By isometric inclusion, all these rows belong to the square minimizer used for the edge since $w\ge n-O(n/T)>v$. Hence the minimal polynomial of $\alpha$ divides $G_x$. There can be at most one nontorsion irreducible unit factor, since each contributes at least $h_n$. This proves the claimed independence. On every edge the construction of the power equation now gives

~~~math
                          \frac{a_z}{a_x}=\frac{|s|}{|r|}.           \tag{10}
~~~

### Coloring by reduction of the height ratios

Choose a prime $P>L$ with $P=(1+o(1))L$, possible by the prime number theorem. In each nontrivial connected component choose a base vertex $x_0$. By (10), every $a_x/a_{x_0}$ is a positive rational with numerator and denominator supported on primes less than $P$. Reduce it modulo $P$ and record its class in $`\mathbb F_P^\times/\{1,-1\}`$.

Adjacent vertices with different heights have different classes. Otherwise $|r|\equiv\pm|s|\bmod P$, impossible by (9) and $|r|\ne|s|$. At a common height the only possible adjacent distinct vertices are $x,x^{-1}$ since $|r|=|s|=1$ and $x^s=z^r$. Thus within each class the remaining edges form a matching. One extra binary choice of color separates them. The whole graph, including isolated vertices, takes at most $P-1$ colors. This proves (8).

### A single missing residue per edge

With the same vertices there is a version requiring no choice of $\delta$. Join a pair if the set

~~~math
           \left\{\sum_{i,j\lt n}c_{ij}x^i z^j:
                            c_{ij}\in\{0,\ldots,n\}\right\}
~~~

misses even one residue. Under the same hypothesis and on the same indices,

~~~math
                  \boxed{\displaystyle
                    \max_p\omega_p\sim\max_p\chi_p\sim\kappa .}        \tag{11}
~~~

Indeed the upper estimate on log support in Theorem 2 holds with these digits, so the roots through $(1-\delta')\kappa/2$ and their inverses form a clique for each fixed $\delta'>0$. For the upper bound (1) fails on an edge, so the construction of the shared field applies. Equation (4) and $B\le\ln p$ give $|r|+|s|\le(1+o(1))\kappa$ and the same coloring works.

Thus a positive uniform rate would follow from any fixed proportional saving in the clique bound in (11) at sufficiently small rates on a set of dyadic indices of positive lower density. For example it suffices to show that every family of $\lceil0.99\kappa\rceil$ such multipliers at these widths contains a distinct pair covering all residues with these digits. The upper bound alone allows the full family of inverse pairs in the proof. No such saving is established here.
