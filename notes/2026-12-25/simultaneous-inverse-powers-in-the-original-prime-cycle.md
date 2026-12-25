# Simultaneous inverse powers in the original prime cycle

## An inequality for ordinary binary sums

Let $p>2^{n-1}$ be an odd prime, and let $x\in\mathbb F_p^\times$ have order at least $n$. Write $S$ for the natural log of the number of subset sums of $1,x,\ldots,x^{n-1}$, and $r$ for the largest number of positions on which all binary sums are distinct. For an integer $B\ge2$ put

~~~math
 \mathcal A_B=\{1\le a\le B:\gcd(a,p-1)=1\},
 \qquad y_a=x^{a^{-1}\bmod (p-1)} .
~~~

Use the **same** bits in every component and put

~~~math
 J_m(B)=\ln\left|\left\{\left(\sum_{j=0}^{m-1} e_j y_a^j\right)_{a\in\mathcal A_B}:
                       e_j\in\{0,1\}\right\}\right|.
~~~

**Theorem.** There are absolute constants $C,K$ such that for $A=\lceil K B\ln(2B)\rceil$,

~~~math
 \boxed{\quad S>C B\ln(2B)\,r
       \quad\Longrightarrow\quad
       2Ar\le n,\qquad J_{Ar}(B)\le C r\ln(2B).\quad}                 \tag{1}
~~~

In particular, for every $1\le m\le n$ under the same hypothesis,

~~~math
                     J_m(B)\ll r\ln(2B)+m/B.                          \tag{2}
~~~

The conclusion includes every eligible composite and every eligible prime power. There is no extra factor counting the components. For example, if $p\equiv2\bmod 3$, all the successive unique cube roots through depth $\lfloor\log_3 B\rfloor$ occur in this one count. Equation (2) follows by partitioning the positions into consecutive blocks of length at most $Ar$, since shifting a block just rescales each component.

There is also a restriction on the primes that can occur. Put $`L_B=\mathop{\mathrm{lcm}}_{a\in\mathcal A_B}a`$. Under the hypothesis of (1),

~~~math
           \boxed{\quad B L_B\ll \big(1+\ln(2r\ln(2B))\big)^3 .\quad} \tag{3}
~~~

Thus failure of this last inequality with a sufficiently large absolute constant proves $r\gg S/(B\ln(2B))$. The proof constructs one number field containing an $L_B$-th root of a lift of $x$.

The main point is to keep one relation polynomial throughout. At a single prime exponent we can remove a substitution from it. For a composite exponent we need a sequence of intermediate roots in the original polynomial, where the argument excluding substitutions is no longer available. We use a nested sequence of divisors and take the prime factors in increasing order.

## The common polynomial

We use the [prefix construction and contraction](forcing-signed-square-roots-from-a-loss-in-dissociated-size.md#a-prefix-and-a-contraction) at price $u=\ln\sqrt2$. Take $K$ sufficiently large, then $C$ sufficiently large in terms of $K$. Since $S\le n\ln2$, we may suppose $n\ge4Ar$ and $p>B$. At some $Ar\le w<2Ar$ there is a monic integral polynomial $G$ with unit constant term, vanishing at a nontorsion algebraic unit $\alpha$ reducing to $x$. Write $D=\deg G$ and $t_w(G)$ for the log Euclidean volume of the $w-D$ fitting coefficient shifts. Then

~~~math
                    X=t_w(G)+uD\ll r\ln(\mathrm e A).                \tag{4}
~~~

Here the constant is absolute even as $B$ varies. Indeed the binary lattice and Sauer bounds in the cited construction give $48r\ln(\mathrm e w/r)$ as an upper bound at each such width. The starting codimension is less than $Ar/2$, so a width with unchanged codimension at the next step exists. The lattice $M$ of all fitting integral multiples of $G$ has the following property. Every linear contraction taking $M$ into the integral kernel at $\alpha$ takes $M$ into itself.

We can arrange $BX/w$ and $BX/\ln p$ as small as required by increasing $K$. We use repeatedly the following consequence of the [one-polynomial estimate (2)](keeping-one-polynomial-in-the-relation-lattices-at-all-later-widths.md#one-polynomial-suffices). If a monic integral $F$ with unit constant term has no root of unity and satisfies

~~~math
             F(\alpha)=0,\qquad \deg F\le w/2,\qquad t_w(F)\ll B X,   \tag{5}
~~~

then $F(x)=0$ after reduction and $S\ll r+B X$. Here $w\ge32768r$. This contradicts the hypothesis of (1) with the chosen $C$. All uses of (5) below have absolute implied constants.

## Volume estimates and reduction of sorted rotations

At a width $W$ we use the following facts for monic integral polynomials with unit constant terms.

* The sum of the costs $t_W$ of a gcd and lcm is at most the sum for the inputs, provided the lcm fits. In fact one also pays the log absolute resultant after dividing out the gcd, by the [volume inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations).
* For $E\mid F$ with $\deg F\le W/4$ one has $t_W(F/E)\ll t_W(F)+t_W(E)+\deg F$. This is the [quotient estimate at half width](removing-roots-of-unity-by-following-the-multiplicities-under-squaring.md#preparing-the-polynomial-at-the-prime). The degree term covers the error in passing to the two circle maxima.
* With $F^{[b]}$ denoting the monic polynomial obtained by raising every root to $b$ with its multiplicity, if this power map is injective on the distinct roots of $F$ then $t_W(F^{[b]})\le t_{bW}(F)$. More generally the [powered layers inequality (7)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) bounds the sum of the costs of the layers at $W$ by $t_{bW}(F)$. The $j$-th layer has multiplicity at $z$ equal to the $j$-th largest multiplicity of $F$ among the $b$ preimages of $z$, counting zeros. In particular the first layer always contains the images of all the roots. For $\deg F\le W/2$, subadditivity in the number of shifts gives $`t_{bW}(F)\le 2b\,t_W(F)`$.

Fix a prime $q\ne p$. For a polynomial $P$ of degree $d$ with $qd\le W/4$, let $C_j$ be the monic polynomial whose multiplicity at $z\ne0$ is the $j$-th largest of $b_{\xi z}$ over $\xi^q=1$, where $b_z$ is the multiplicity in $P$. Thus $C_j(T)=L_j(T^q)$ for the powered layers $L_j$. All are integral by conjugacy, and

~~~math
                  \sum_j t_W(C_j)\le q t_W(P).                       \tag{6}
~~~

This follows by [sorting the rotations](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) with pairwise lcm and gcd operations over the cyclotomic field, then averaging over embeddings.

**Reduction lemma.** Suppose $2(q-1)t_W(P)<\ln p$. Points at which $b_z$ is the strict maximum among the $q$ rotations cannot reduce to two distinct $q$-rotations of each other. The same assertion holds for strict minima, including missing points of multiplicity zero.

Indeed, put $P_\xi(T)=\xi^{-d}P(\xi T)$, $E_\xi=\gcd(P,P_\xi)$. The product over $\xi^q=1$, $\xi\ne1$ of

~~~math
                 \mathop{\mathrm{Res}}(P/E_\xi,P_\xi/E_\xi)
~~~

is a nonzero rational integer by conjugacy and integrality. The log absolute value of each factor is at most $2t_W(P)$ by the volume inequality and invariance of the volume under rotation. Thus no factor vanishes after reduction. If $z,z'$ are strict maxima with $\overline{z'}=\bar\xi\bar z$, then $P/E_\xi$ vanishes at $z$ and $P_\xi/E_\xi$ vanishes at $\xi^{-1}z'$, a contradiction. For strict minima interchange the two quotients. All points considered are units, and $p\ne q$ ensures that distinct rotations stay distinct.

## Excluding all single-prime rotations at the marked root

For every prime $q\le B$ with $q\nmid p-1$ we claim

~~~math
                G(\xi\alpha)\ne0\qquad(\xi^q=1,\ \xi\ne1).            \tag{7}
~~~

Such a prime is odd. Write $G(T)=P(T^R)$ with $R$ the greatest possible power of $q$, and put $\beta=\alpha^R$, $W=\lfloor w/R\rfloor$. Splitting the shifts by residue class gives

~~~math
                 \deg P=D/R,\qquad t_W(P)\le X/R .
~~~

In particular $q\deg P\le W/4$ and the reduction lemma applies. At least one of the $q$ rotations of $\beta$ is missing from $P$. Otherwise all $qR$ rotations of $\alpha$ are roots of $G$. For each member of $M$, extracting any residue class of positions modulo $qR$ then gives a relation at $\alpha$ by Fourier inversion. This coordinate projection must preserve $M$ by contraction. The class containing the constant coefficient of $G$ would be divisible by $G$ and hence be $G$ itself, contrary to maximality of $R$.

Write $t$ for the number of occupied rotations of $\beta$. We use the sorted $C_j$ for $P$.

* If $2\le t\le q-2$, then $U=C_2/C_{q-1}$ vanishes at $\beta$ and has no torsion root. Indeed among the $q$ rotations of a root of unity at least $q-1$ have the same order and hence the same multiplicity in $P$. This follows by separating the $q$-part of the order. For a $q$-part of size at least $q^2$ all orders agree, and otherwise precisely one point has order prime to $q$. The quotient estimate gives $t_W(U)\ll q X/R$ by (6). Now $U(T^R)$ satisfies (5), since its degree is at most $qD$ and its cost at $w$ is at most $`R\,t_{W+1}(U)\le2R\,t_W(U)`$.
* If $t=q-1$, the unique missing point $\xi\beta$ with $\xi\ne1$ is a strict minimum. The polynomial $C_{q-1}/\gcd(C_{q-1},P)$ is integral and its roots are exactly the strict minima. Thus Frobenius takes the reduction of $\xi\beta$ to the reduction of another strict minimum. As $\bar\beta=x^R$, this is a distinct rotation since $q\nmid p-1$. The reduction lemma excludes it.

It remains that $t=1$. Form

~~~math
             V=P/\gcd(P,C_2),\qquad Z=V^{[q]}=L_1/L_2 .             \tag{8}
~~~

The multiplicity in $V$ at $z$ is $(b_z-\max_{\xi\ne1} b_{\xi z})_+$ using the $q$-th roots of unity. Thus $V$ contains $\beta$ and at most one point per orbit. This proves the identity for $Z$. Every torsion point in $V$ has order prime to $q$, since a point of order divisible by $q$ shares its multiplicity with at least one other rotation. Hence raising to $q$ permutes each torsion class of $V$ with multiplicity. In particular $U=V/\gcd(V,Z)$ has no torsion root.

We have $t_W(V)\ll q X/R$ by (6). For $Z$ the powered layers inequality gives

~~~math
                  t_W(L_1)+t_W(L_2)\le t_{qW}(P)\le2q t_W(P).
~~~

Taking the quotient gives $t_W(Z)\ll q X/R$ and consequently $t_W(U)\ll q X/R$. If $Z(\beta)\ne0$, then $U(T^R)$ again satisfies (5). Therefore there is a $\gamma$ in $V$ with $\gamma^q=\beta$. Its reduction belongs to $\mathbb F_p$ because Frobenius permutes the reduced roots of $V$ and the reduction lemma excludes every other rotation.

If $R>1$, the unique $q$-th root of $x^R$ in $\mathbb F_p$ is $x^{R/q}$. Consequently $\gamma=\alpha^{R/q}$ even before reduction, since their ratio is a $q$-th root of unity. For $f\in M$ put $f_0(T)=\sum_j f_{Rj}T^j$. Then $P\mid f_0$, so the contraction

~~~math
                        f\longmapsto f_0(T^{R/q})
~~~

takes $M$ into relations at $\alpha$ and hence into $M$. It sends $G$ to a nonzero polynomial of degree $D/q$, a contradiction. Thus $R=1$ and $t=1$, proving (7).

## Composite exponents with a linear cost

Fix $a\in\mathcal A_B$ with $a>1$. Factor it with repetitions,

~~~math
      a=q_1\cdots q_k,\qquad 3\le q_1\le\cdots\le q_k,\qquad
                d_i=\prod_{j=1}^i q_j,\quad d_0=1 .
~~~

For each $q$ occurring here use $C_{2,q}$ for the second sorted rotation polynomial of $G$ at $q$. Put

~~~math
  V_i=G\Big/\mathop{\mathrm{lcm}}_{i\le j\le k}\gcd(G,C_{2,q_j})
                  \quad(1\le i\le k),\qquad V_0=V_1 .
~~~

These are nested divisors $V_0\mid V_1\mid\cdots\mid V_k\mid G$. At each root of $V_i$ the multiplicity in $G$ strictly exceeds that at every nontrivial rotation by any suffix prime $q_j$, $j\ge i$. By (7), $V_0(\alpha)=0$. The gcd and lcm bounds, (6) and the quotient estimate show that

~~~math
             t_w(V_i)\ll X\sum_{j=i}^k q_j\qquad(1\le i\le k).        \tag{9}
~~~

Indeed the intermediate lcms divide $G$, and there is only one quotient at the end.

We construct roots $\alpha_i$ of $V_i$ with $\alpha_0=\alpha$ and $\alpha_{i+1}^{q_{i+1}}=\alpha_i$. For $0\le i<k$ set

~~~math
       Z_i=V_{i+1}^{[q_{i+1}]},\qquad
                       U_i=V_i/\gcd(V_i,Z_i).
~~~

Every torsion root of $V_i$ has order prime to $q_{i+1}$ by the strict maximum property. It occurs with at least its full multiplicity in $Z_i$ by conjugacy and nesting. Thus $U_i$ has no torsion root.

We claim that $d_i t_w(U_i)\ll aX$. First, for $1\le j<k$,

~~~math
       \frac{d_j}{a}\sum_{\ell=j}^k q_\ell
                      \le\frac{k-j+1}{3^{k-j-1}}\le2 .
~~~

Also $\sum_{j=1}^k q_j\le a$. Thus $d_i t_w(V_i)\ll aX$ for $0\le i<k$, and when $i+1<k$ we have

~~~math
      d_i t_w(Z_i)\le 2d_{i+1} t_w(V_{i+1})\ll aX
~~~

by injectivity on the roots of $V_{i+1}$. At the final step use (8) for $G$ and $q_k$ directly. The two powered layers give $t_w(Z_{k-1})\ll q_k X$. This avoids paying $q_k$ twice. The claim follows by the gcd and quotient estimates, since $d_i D\ll aX$.

If $Z_i(\alpha_i)\ne0$, take $F$ to be the first powered layer of $U_i$ at exponent $d_i$. It contains $\alpha_i^{d_i}=\alpha$, has no torsion root, and

~~~math
         \deg F\le D,\qquad t_w(F)\le t_{d_i w}(U_i)
                                    \le2d_i t_w(U_i)\ll aX .
~~~

This contradicts (5). We therefore obtain the required $\alpha_{i+1}$. It is unique among the roots of $V_{i+1}$ by strict maximality, so it belongs to $\mathbb Q(\alpha_i)$ by conjugacy. Its reduction belongs to $\mathbb F_p$ inductively, since Frobenius could only move it to another $q_{i+1}$-rotation and the reduction lemma for $G$ excludes this. This completes the construction.

## Counting the simultaneous readings

We have found for every $a\in\mathcal A_B$ a root of $G$ in $\mathbb Q(\alpha)$ whose $a$-th power is $\alpha$ and whose reduction is $y_a$. In particular every member of $M$ vanishes simultaneously at all $y_a$ after reduction. The [binary lattice comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) for the columns $(y_a^j)_{a\in\mathcal A_B}$ gives

~~~math
                   J_{Ar}(B)\le J_w(B)\le2X .
~~~

This proves (1).

Finally $\gcd_{a\in\mathcal A_B}(L_B/a)=1$, so multiplying integer powers of the constructed roots by Bézout gives a unit $\delta\in\mathbb Q(\alpha)$ with $\delta^{L_B}=\alpha$. Its degree equals that of $\alpha$ and is at most $D$. The product over embeddings, Jensen's inequality on the orthogonalized shifts and (4) give

~~~math
      L_B\ln M(\delta)=\ln M(\alpha)\le\ln M(G)
                  \le\frac{X}{w-D}\ll 1/B .
~~~

The [cubic lower bound on log measure](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution), with finiteness at bounded degree, yields (3).

## A consequence over a number field

Let $\alpha$ be any nontorsion algebraic unit, and now take $S,r$ for the first $n$ powers of $\alpha$ itself. Set $K_0=\mathbb Q(\alpha)$ and

~~~math
             D_B=\mathop{\mathrm{lcm}}\{a\le B:a\ge1,
                       \ \mu_q\not\subset K_0\text{ for every prime }q\mid a\},
~~~

where $\mu_q$ denotes all $q$-th roots of unity. The same absolute threshold gives

~~~math
             S>C B\ln(2B) r\quad\Longrightarrow\quad
                         \alpha\in (K_0^\times)^{D_B}.                \tag{10}
~~~

In particular, at every width $S\ll r$ with an absolute constant for a real algebraic unit that is not a cube in its own field. For example, the constant is uniform for $\alpha=(1+\sqrt2)^{2^j}$ as $j$ grows. Each generates $\mathbb Q(\sqrt2)$ and has at least $j$ successive square roots in it. A cube root there would give a cube root $v$ of $1+\sqrt2$ there by Bézout. Such a $v$ would be an algebraic integer of norm $-1$, with trace $v-1/v$ strictly between zero and one. For real units (10) uses the lcm of **all odd** integers up to $B$.

Indeed construct $G$ in the algebraic kernel directly as in the cited prefix argument. The only changes are to the two uses of reduction in proving (7). A unique missing rotation of $\beta$ is fixed by all automorphisms fixing $\beta$, so its ratio to $\beta$ would be a nontrivial $q$-th root of unity in $K_0$. When $R>1$ in the singleton case, uniqueness puts $\gamma$ in $\mathbb Q(\beta)$, so $\gamma/\alpha^{R/q}$ must equal one by the same field restriction. The contraction still gives the contradiction. The composite argument now runs entirely in $K_0$ and Bézout proves (10).

The estimate leaves open whether $S\gg n$ uniformly. In particular, it allows both $S$ and $r$ to be sublinear and comparable.
