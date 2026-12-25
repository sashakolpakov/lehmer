# Different multiplicity limits at each residual degree

## Spending one total degree allowance

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$, $d=\deg P$ and $H=\ln M(P)$. Fix a prime $\ell$ and $C>0$. Choose arbitrary nonnegative integers $c_j$ with

~~~math
  c_j=0\text{ if }\ell^j<(\ln d)^8,\qquad
                 \sum_{j\ge1} c_j\ell^j\le Cd .                     \tag{1}
~~~

For each $j$ count the irreducible factors of $P\bmod\ell$ of degree $j$ and the self-reciprocal irreducible factors of degree $2j$, up to multiplicity $c_j$. Use the larger cap if both rules cover a factor and count it just once. Write $E$ for their total degree with these multiplicities.

**Theorem.** Uniformly over the choices in (1),

~~~math
                       H\to0\quad\Longrightarrow\quad E=o(d).       \tag{2}
~~~

For example one can spend the whole allowance on a set of $r$ degrees above the cutoff chosen after factoring the reduction, allowing $\lfloor d/(r\ell^j)\rfloor$ copies at each. The degrees can be scattered and $r$ can grow arbitrarily slowly. More generally the allocation can be unequal. A positive fraction covered this way gives a uniform positive lower bound for $H$.

For ordinary factors alone, take the largest multiplicity $m_j$ of any irreducible factor of degree $j$ in the reduction, or zero if absent. If $\sum_{j:\ell^j\ge(\ln d)^8}m_j\ell^j\le Cd$, then only $o(d)$ degree can lie above the cutoff as $H\to0$. We do not have such an upper bound for general $P$. The last two sections lower the cutoff to any fixed iteration of the logarithm and apply the result to ordinary sums in a prime field. The [equal allocation bound](rotating-the-variable-at-many-frobenius-powers.md#a-higher-multiplicity-allowance-over-finite-fields) still applies at small degrees.

## A grid with different powers in the second variable

Here is the arithmetic estimate used below. Fix $0<\delta\le1$ and an integer $B\ge1$. Let $\nu_i$ be positive powers of $\ell$ including $1$, and $a_i$ nonzero integers, on a finite nonempty index set. Suppose the rational numbers $a_i/\nu_i$ are distinct and at most $B$ of them have any given $\ell$-adic valuation. Put

~~~math
     b=1+\sum_i|a_i|,\qquad k=1+\sum_i\nu_i,\qquad J=\ln(2bk).
~~~

There are constants $C_1,c_1>0$ depending only on $\delta,B,\ell$ such that for integers $q\ge b$,

~~~math
 \begin{split}
    d\ge C_1 b k J^2,\qquad
   \deg\gcd\left(P\bmod\ell,\prod_i(T^{q\nu_i-a_i}-1)\right)\ge\delta d
       \quad\Longrightarrow\quad
                              kqH/d\ge c_1 .                         \tag{3}
 \end{split}
~~~

We first deduce (2). Discard zero caps, and increase each remaining cap to the least power of $\ell$ above or equal to it. This costs at most a factor $\ell$ in (1). Keep the notation $c_j$. A degree $j$ root has order dividing $\ell^j-1$. On a self-reciprocal irreducible orbit of length $2j$, inversion is the unique involution in the cyclic group of Frobenius shifts, so the order divides $\ell^j+1$. Both types with their multiplicities are therefore covered by the periods $c_j(\ell^j\pm1)$ in characteristic $\ell$.

Take $q$ the largest power of $\ell$ at most $d/(\ln d)^4$, for $d$ large. The indices with $c_j\ell^j<q$ contribute at most $\sum 2c_j\ell^j\ll_{\ell,C} q\ln d=o(d)$ since there are $O_{\ell,C}(\ln d)$ indices. This uses the degrees of the two period polynomials themselves. For the remaining indices take

~~~math
                  \nu_i=c_j\ell^j/q,\qquad a_i=\pm c_j .
~~~

If there are none the claim holds already. These $\nu_i$ are powers of $\ell$, and the slopes are $\pm q/\ell^j$, so $B=2$ works. We have $k=O_{\ell,C}((\ln d)^4)$, $kq=O_{\ell,C}(d)$ and $b=O_{\ell,C}(d/(\ln d)^8)$, hence $b k J^2=o(d)$ and $b\le q$. A fixed positive fraction in this remaining range contradicts (3) when $H\to0$. Here $d\to\infty$ by bounded-degree finiteness and Kronecker's theorem.

## Controlling common factors of the rotations

We give a counting lemma for rotating **either** variable of an irreducible polynomial $D(T,U)$ over $\mathbb Q$. Suppose both variables occur and $D$ is divisible by neither $T$ nor $U$. For one chosen variable let $C$ be a cyclic group of $\ell$-power order rotating that variable by roots of unity. Identify polynomials up to nonzero scalars. Let $C_0$ be the stabilizer of $D$.

**Lemma.** In $\prod_{\xi\in C}D^\xi$ every absolutely irreducible factor has the same multiplicity $s$, with

~~~math
                     |C_0|\le s\le\ell |C_0|.                       \tag{4}
~~~

Here $D^\xi$ means rotation. Choose an absolute factor $D_1$. The absolute factors of $D$ are distinct and conjugate over $\mathbb Q$, by irreducibility in characteristic zero. Let $C_1$ be the stabilizer of $D_1$. Every rotation fixing $D_1$ fixes every conjugate, since conjugating a generator of a group of roots of unity gives another generator of that group. Thus $C_1\subseteq C_0$.

Write $C/C_1$ additively as $\mathbb Z/\ell^e$. Let $S$ be the residues whose rotations carry $D_1$ to a factor of $D$. The Galois subgroup preserving the rotation orbit of $D_1$ acts on $\mathbb Z/\ell^e$ by affine maps $x\mapsto ax+b$ with $a$ a unit, by the cyclotomic action. Its orbit of zero is exactly $S$. Indeed any conjugation taking $D_1$ into that rotation orbit preserves the entire orbit. Let $Y$ be the additive period subgroup of $S$. Its preimage in $C$ equals $C_0$. One inclusion follows by rotating the factors of $D$. For the other, a period preserves the subset of factors in this orbit and all corresponding subsets in conjugate orbits, since the period subgroup is preserved by multiplication by units. Those subsets cover all factors of $D$.

In the quotient by $Y$ the image of $S$ is still an affine orbit and has no nonzero additive period. The affine image group has trivial translation kernel, since translations in the image preserve the orbit. It therefore embeds into the unit group and is abelian. We show that its orbit of zero has size at most $\ell$. This is immediate on a trivial quotient. On a nontrivial quotient, take an element $x\mapsto ax+b$ with $a\equiv1\bmod\ell$ for odd $\ell$, or $a\equiv1\bmod4$ for $\ell=2$ (using the kernel of reduction to modulus at most four). Its iterates on zero fill the additive subgroup generated by $b$. Indeed for a lift of $a$ satisfying the same congruence,

~~~math
              v_\ell(1+a+\cdots+a^{j-1})=v_\ell(j).
~~~

This follows by factoring $j$ into a part prime to $\ell$ and successive factors $\ell$, using the binomial theorem on each geometric sum of length $\ell$. The assertion includes $a=1$. By commutativity, its iterates from any point of the orbit of zero fill a translate of the same subgroup. This would give a nonzero period unless $b=0$. Thus the indicated kernel fixes zero and the orbit has size at most $\ell-1$ for odd $\ell$ or two for $\ell=2$.

Finally the multiplicity of $D_1$ in the full product equals $|C_1||S|$. All factors have the same multiplicity by rotations and Galois conjugacy. Since $|C_1||Y|=|C_0|$, this proves (4).

## The auxiliary polynomial and vertical rotations

Suppose (3) fails along a sequence with $d/(bkJ^2)\to\infty$ and $kqH/d\to0$. The degree of the period product is less than $kq$, so $\delta d\le kq$. By the [fixed grid bound](a-height-gap-from-a-fraction-of-the-residual-roots.md#a-modular-common-divisor) we may assume $k\to\infty$. Use

~~~math
          g(T,U)=T^{\sum_i\max(0,-a_i)}
                         \prod_i(U^{\nu_i}-T^{a_i}) .
~~~

It has $T$-degree $b-1$, $U$-degree $k-1$ and unit leading monomial coefficient, and $g(T,T^q)$ is the required product up to sign and a power of $T$. Write $\mathfrak m$ for log Mahler measure in both variables. Apply the [auxiliary polynomial construction through (3)](rotating-the-variable-at-many-frobenius-powers.md#an-equation-over-the-rational-function-field). The parameter checks there use only these degrees, the unit coefficient and the specialized gcd. They apply here since $\ell$ is fixed and $1+J/\ln\ell=O_\ell(J)$. Thus we obtain a primitive irreducible integral $F(T,U)$, of $U$-degree $m\ge1$, outside the cyclotomic exception, with

~~~math
                        \mathfrak m(F)=o(m/k).
~~~

In the algebraic closure of the completed Gauss field of $\mathbb Q_\ell(T)$, use $v(\ell)=1$. At least $\theta m$ roots $u$ of $F$ in $U$ satisfy $v(g(T,u))\ge\lambda$, for fixed $\theta>0$ and $0<\lambda\le1/2$. Each such $u$ has norm one and satisfies exactly one of

~~~math
                    v(u^{\nu_i}-T^{a_i})\ge\lambda .                 \tag{5}
~~~

Indeed two different factors cannot have positive valuation, since the residue of $T$ is transcendental and the slopes differ. A constant root cannot satisfy (5), so $F$ depends on $T$.

Let $V$ be the largest power of $\ell$ dividing every $U$-exponent of $F$, and write

~~~math
    F(T,U)=D(T,U^V),\quad n=\deg_U D=m/V,\quad K=k/V,\quad
                 \mathfrak m(D)=\mathfrak m(F)=o(n/K).               \tag{6}
~~~

The polynomial $D$ is primitive irreducible and outside the cyclotomic exception, since a cyclotomic monomial substitution there would only give cyclotomic factors in $F$. Its vertical stabilizer among $\ell$-power rotations of $U$ is trivial by the nonzero constant coefficient in $U$ and maximality of $V$.

For each of the $n$ roots $w$ of $D$ the $V$ preimages under $u\mapsto u^V$ differ by roots of unity. Only one index $i$ can occur above a given $w$, since these roots of unity all reduce to one. At most $C_\lambda\nu_i$ preimages qualify for (5). Indeed for their quotients $\xi$ one needs $v(1-\xi^{\nu_i})\ge\lambda$, and an $\ell$-power root of unity this close to one has order at most $1+2/\lambda$ by $v(1-\zeta_{\ell^a})=1/\varphi(\ell^a)$ for a primitive root of order $\ell^a>1$.

Fix a power $R_0$ of $\ell$ so large that $C_\lambda/R_0<\theta/2$. Discard indices with $\nu_i<V/R_0$. They cost at most $\theta m/2$ roots by the preceding count. For the others define

~~~math
               l_i=R_0\nu_i/V,\qquad p_i=R_0a_i .
~~~

These $l_i$ are positive integral powers of $\ell$ including one, and $\sum_i l_i\le R_0K$. Raising (5) to the corresponding power gives, on at least $\theta n/2$ distinct roots $w$,

~~~math
                   v(w^{l_i}-T^{p_i})\ge\lambda .                   \tag{7}
~~~

Here $w^{l_i}=u^{R_0\nu_i}$, and raising two units to $R_0$ preserves the lower bound on the valuation of their difference. Again the index is unique.

In particular $K\ge1/R_0$. By (6) and the [one-variable bound](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md), $n\to\infty$ and

~~~math
                        K\ll n\ln^3(3n) .                           \tag{8}
~~~

The key issue in (7) is that the guaranteed valuation for a **pair** of roots in one class can be as small as $\lambda/l_i$.

## Discriminants after removing repetitions

For any two roots satisfying (7) at the same index one has $v(w-w')\ge\lambda/l_i$. Indeed $(w-w')^{l_i}$ agrees with $w^{l_i}-(w')^{l_i}$ modulo the ideal of elements of valuation at least one by the binomial theorem. Suppose a squarefree polynomial in $U$ over $\mathbb Z[T]$, of $U$-degree $N$ and log measure $M_0$, has $e_i$ roots satisfying (7) at each of some indices $I$. The [discriminant estimate](rotating-the-variable-at-many-frobenius-powers.md#the-discriminant-of-many-rotations) with each pair charged its own valuation yields

~~~math
     \lambda\ln\ell\sum_{i\in I}\frac{e_i(e_i-1)}{l_i}
                       \le N\ln N+2(N-1)M_0.                        \tag{9}
~~~

Indeed the normalized distances of all remaining pairs are at most one in absolute value, and the extracted factors with the leading coefficient give a power of the Gauss norm, at most one. The resulting divisibility of the integral discriminant gives the lower bound on its measure. Hadamard on the squared Vandermonde gives the upper bound after integration in $T$.

If $\sum_{i\in I}e_i\gg N$ then Cauchy–Schwarz in (9) gives

~~~math
        \frac{1}{\sum_{i\in I}l_i}
                 \ll \frac{\ln(2N)}{N}+\frac{M_0}{N} .              \tag{10}
~~~

Indeed $\sum e_i/l_i\le N$. With $D$ and all the retained indices, (6), (7) and (10) imply $K\gg n/\ln(2n)$.

Suppose now that a cyclic group $C$ of rotations of one of the variables of $D$ preserves (7) at each index in $I$, meaning that each rotated copy still has at least the original number of qualifying roots at that index. Use the entire group in the product of rotated polynomials. It has rational integral coefficients since all rotations are by roots of unity and the group is Galois invariant. Its distinct absolute factors all have multiplicity $s$ as in (4). Thus the product equals an integer constant times the $`s`$th power of a primitive integral polynomial, by unique factorization and Gauss's lemma. There are no purely horizontal factors, since $D$ is primitive in $U$ over $\overline{\mathbb Q}[T]$. The primitive polynomial is squarefree in $U$ and has

~~~math
       N=n|C|/s,\qquad M_0\le (|C|/s)\mathfrak m(D).
~~~

Each count from $D$ is multiplied by at least $|C|/s$ since every root in the product occurs exactly $s$ times. Hence if $I$ captures a positive fraction of the $n$ roots and $|C|/|C_0|\ge n^{1/3}$, (4) and (10) give

~~~math
       \frac1K\ll \frac{\ln(2N)}{N}+\frac{\mathfrak m(D)}{n}
                     =o(1/K)
~~~

by (6), (8) and $N\ge n^{4/3}/\ell$. Thus any such set of indices captures only $o(n)$ roots.

## Rotating both variables in turn

Take $R$ the least power of $\ell$ at least $n^{1/3}$. For $l_i\ge R$, all $`R`$th roots of unity rotating $U$ preserve (7) since $R\mid l_i$. The vertical stabilizer is trivial. These indices therefore account for only $o(n)$ roots.

Let the horizontal stabilizer among $\ell$-power rotations of $T$ have order $\ell^v$. It is finite because $D$ depends on $T$ and has no factor $T$. All indices with $v_\ell(p_i)\ge v+\log_\ell R$ permit rotation of $T$ by every root of unity of order dividing $\ell^v R$. Indeed these rotations preserve $T^{p_i}$, and extend isometrically to the algebraic closure of the completed Gauss field after adjoining the roots of unity to the coefficient field. Their stabilizer index is $R$, so these indices also account for only $o(n)$ roots.

For any occupied index one must have

~~~math
                      \ell^{v-v_\ell(p_i)}\le C_\lambda n .
~~~

To see this when $v_\ell(p_i)<v$, rotate by the horizontal stabilizer. It gives (7) with $T^{p_i}$ multiplied by each of the $\ell^{v-v_\ell(p_i)}$ corresponding phases. For a fixed root $w$ at most $C_\lambda$ such phases are possible by the same root-of-unity distance estimate as in (5).

Thus at all remaining occupied indices $v_\ell(p_i)$ is confined to an interval of length $O(\ln n)$, and $0\le v_\ell(l_i)<\log_\ell R$. Their differences are $v_\ell(a_i/\nu_i)+v_\ell(V)$, with the same shift for every index. By the bounded repetition hypothesis only $O_B(\ln n)$ indices remain. They have

~~~math
                    \sum l_i\ll_{\ell,B} n^{1/3}\ln n=o(K)
~~~

since $K\gg n/\ln(2n)$. They still account for at least $\theta n/2-o(n)$ roots. Applying (10) to $D$ on just these indices gives $1\ll (\sum l_i)(\ln(2n)/n+\mathfrak m(D)/n)=o(1)$ by the displayed bound and (6). This contradiction proves (3).

## Shorter periods and powers of the unit

The proof also works if the two period polynomials for a degree $j$ are used directly. More precisely, write $\ln_{[r]}$ for the $r$-fold iterated natural logarithm, with $r\ge1$ **fixed**. In (1) we may replace $(\ln d)^8$ by $(\ln_{[r]}d)^8$. With $c_j$ powers of $\ell$ whenever positive, the stronger conclusion is

~~~math
   \deg\gcd\left(P\bmod\ell,
          \prod_{j:c_j>0}\prod_{\pm}(T^{c_j(\ell^j\pm1)}-1)\right)=o(d)
                     \qquad (H\to0).                                \tag{11}
~~~

For $r=1$ this follows from the proof of (2), using the degree bound on the omitted factors of the product. A factor discarded from a product can lower the gcd degree by at most its own degree.

Here is the scaling detail for the induction. Suppose a positive fraction of the gcd degree is contributed by a product whose periods are all divisible by a common power $A$ of $\ell$. Write $D_0=d/A$, $\beta=\alpha^A$ and let $P'$ be the minimal polynomial of $\beta$. Then $d'=\deg P'\ge D_0$ by the degree tower, and the absolute logarithmic height of $\beta$ is $H/D_0$. We can run the proof of (3) on the periods divided by $A$ provided

~~~math
     D_0\to\infty,\quad bkJ^2=o(D_0),\quad
        kq\asymp D_0,\quad q\ge b,\qquad H\to0 .                   \tag{12}
~~~

Indeed the [valuation sum for the original gcd](a-height-gap-from-a-fraction-of-the-residual-roots.md#from-polynomial-gcd-to-small-values-at-embeddings) gives a fixed positive fraction of conjugates on which the product has valuation at least a fixed positive constant. At the corresponding conjugates of $\beta$ the product with divided periods takes exactly the same values. The power map has constant fiber size on the conjugate sets by Galois transitivity. This preserves the fraction of good rows, without needing an estimate for the gcd of $P'$ modulo $\ell$.

For clarity, in the [construction of the auxiliary equation](integral-bases-on-a-growing-grid-of-intervals.md#the-auxiliary-polynomial) use those rows with a fixed smaller positive $\rho$ for both their fraction and the valuation threshold. The degree tests use only bounds of order $o(D_0)$ against $d'\ge D_0$. In the height estimates $bA_{\rm grid}=o(q)$ for $A_{\rm grid}=1+J/\ln\ell$ and $kqH/D_0\to0$. In particular in the [last rectangle](integral-bases-on-a-growing-grid-of-intervals.md#returning-the-lattice-calculation-to-the-actual-powers) one has $Xm=O(bkJ^2)=o(D_0)$, giving $XH/D_0=o(1)$ directly. All upper bounds involving the absolute height thus hold even if $d'/D_0$ grows. If $b,k$ stay bounded, one may first increase the grid width parameter to $\lfloor\sqrt{D_0}\rfloor$ to make $J\to\infty$ while preserving (12). The auxiliary construction with $\eta=1/k$ gives the same estimate $\mathfrak m(F)=o(m/k)$ and the same positive fraction in (5). For bounded $k$ this already contradicts the one-variable bound when $m$ stays bounded, and for $m\to\infty$ it contradicts (9) applied to $F$ using the original classes (5) with $\sum\nu_i<k$. For growing $k$ the rest of the proof of (3) is unchanged.

Now assume (11) for $r$ and put $X=\ln_{[r]}d$. To prove it for $r+1$ only the range

~~~math
                         (\ln X)^8\le\ell^j\lt X^8
~~~

remains. Discard $c_j\ell^j<d/(\ln X)^4$. There are $O_\ell(\ln X)$ indices so this costs $o(d)$ in degree. Every retained $c_j$ is divisible by the largest power $A$ of $\ell$ at most $d/X^{10}$, since $c_j\ge d/(X^8(\ln X)^4)$. Thus $D_0\asymp_\ell X^{10}$. Take $q$ the largest power of $\ell$ at most $D_0/(\ln X)^4$ and use both signs with

~~~math
                    \nu_i=c_j\ell^j/(Aq),\qquad a_i=\pm c_j/A .
~~~

The first expression is a positive integral power of $\ell$ or one. Here $k=O_{\ell,C}((\ln X)^4)$, $b=O_{\ell,C}(D_0/(\ln X)^8)$, and $J=O_\ell(\ln X)$. If the retained product contributes positive relative degree, its degree before division is at least a fixed multiple of $d$, forcing $kq\gg D_0$. Thus (12) holds, a contradiction. This proves the induction. It gives no estimate uniform in the number of iterations.

## Consequence for simultaneous binary choices

In the [sum of independently chosen parity classes](adding-several-binary-classes-through-successive-parities.md#independent-choices-at-the-original-prime) one may augment each local list by **any** collection of periods

~~~math
          2^a(2^j\pm1),\qquad a\ge0,\quad j\ge1,\quad
          2^j\ge(\ln_{[r]}D)^8,\qquad \sum_{\rm added}q\le KD         \tag{13}
~~~

for fixed $r,K$ and large $D$. Use the lcm of all period polynomials to define the parity class and its length, keeping the original length and support restrictions. The conclusion there is unchanged.

Indeed under $`s_*\to0`$ the common lift has $D\le(9/8+o(1))d$ and $H\to0$. At each $j$ take the largest $2^a$ used with either sign as $c_j$. Its cost $c_j2^j$ is at most twice the corresponding period. In characteristic two the lcm for these extra constraints divides the product in (11), since the largest power covers every smaller power. If $D/d\to0$, the total added degree is $o(d)$ directly. Otherwise pass to a subsequence where $D\asymp d$ and apply (11) at depth $r+1$ to absorb the change of scale in (13). In either case the extra gcd degree is $o(d)$ uniformly, exactly the estimate needed for the parity injection in the lift. This proves the extension by subsequences.

For instance one may choose $r'$ degrees $j$ with $2^j$ between $(\ln D)^8$ and $D/(2r')$ and spend a period of order $D/r'$ at each by choosing the exponent $a$. For $r'\to\infty$ the sum of the square-root weights from the earlier theorem diverges, yet the total in (13) stays bounded by $D$ if each period is rounded down to at most $D/r'$. The interval length can be taken at most $2D$ if it fits in the prime word. The conditional lower bound still grows logarithmically in the number of independently chosen classes. Uniform exponential growth for arbitrary powers remains open.
