# Affine symmetries of the coefficient word of a first-drop candidate

Let $P=\sum_{j=0}^d a_j T^j$ be a monic reciprocal minimal polynomial of a nontorsion algebraic unit. In particular $a_0=a_d=1$. Pad its coefficient list by zeros to any odd length $m>d$ and index the result on $\mathbb Z/m$. Let $\ell$ be any rational prime. Suppose a unit $u\bmod m$, a residue $b\bmod m$, and a nonzero scalar $\lambda\in\mathbb F_\ell$ satisfy
~~~math
        a_{uj+b}=\lambda a_j\pmod\ell\quad\text{for every }j,
        \qquad (u-1)d+2b\ne0\pmod m.                                  \tag{1}
~~~
Then the Mahler measure satisfies $M(P)>2^{1/4}>1.188$. In particular, at the first strict loss of the degree-ten benchmark **no** winning polynomial can satisfy (1), in any characteristic. A strict loss has a reciprocal even-degree winner of measure below $1.1763$. For $m=d+1$, (1) excludes every nonidentity permutation $j\mapsto uj$ of the coefficient indices that preserves the word even up to scalar. In this case the nonzero coefficient $a_0$ forces the scalar to be one. More generally the only affine symmetries available at these bounds fix the center $d/2$ in the odd cycle. [First-drop comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

## Reflection forces a binomial gcd

Reciprocity and the padded zeros give the reflection $j\mapsto d-j$ on the whole cycle. Conjugating this reflection by $j\mapsto uj+b$ gives a second reflection $j\mapsto ud+2b-j$ preserving the word exactly, since the two scalar factors cancel. Their composition is translation by $s=(u-1)d+2b$. Put $h=\gcd(s,m)$ and $k=m/h$. The coefficients are periodic of period $h$. The odd number $k$ is at least three. With $C(T)$ the polynomial of the first $h$ coefficients, this gives
~~~math
       \bar P(T)=C(T)(1+T^h+\cdots+T^{(k-1)h}),\qquad
       r=\deg\gcd(\bar P,T^m-1)\ge m-h\ge 2m/3 .
~~~
This is polynomial division with multiplicities even when $\ell\mid m$.

For every integer $v\ge0$ the polynomial $T^{m\ell^v}-1$ factors into $v+1$ integral factors $\Phi_{\ell^i}(T^m)$ for $0\le i\le v$. Each is divisible by $T^m-1$ after reduction modulo $\ell$, including $\Phi_1(T^m)=T^m-1$. Multiplication by each factor on $\mathbb Z[T]/P$ has nullity at least $r$ modulo $\ell$ by polynomial division. Its determinant is nonzero by nontorsion and divisible by $\ell^r$ by integral Smith normal form. Multiplying determinants and bounding the resultant at all complex roots therefore gives
~~~math
       m\ell^v\log M(P)\ge(v+1)r\log\ell-d\log 2 .                     \tag{2}
~~~
Indeed $|z^L-1|\le2\max(1,|z|)^L$ at every root and positive $L$. For $\ell=2$ take $v=2$, giving a lower bound strictly greater than $(\log2)/4$ for $\log M(P)$ since $3r-d>m$. For $\ell=3$ take $v=1$, giving more than $((4/3)\log3-\log2)/3>(\log2)/4$. For $\ell\ge5$ take $v=0$, giving more than $(2/3)\log5-\log2>(\log2)/4$. The same $2$-adic test applies to the actual powered root polynomial at any dyadic score width, since raising roots to $2^j$ preserves the polynomial modulo two.

For an equivalent integer restriction set $m=d+1$. For any affine permutation with $2b\ne u-1\bmod m$, the gcd of the integers $a_{uj+b}-a_ba_j$ must be one in absolute value at a first-drop winner. If a prime divided all these differences, $a_b$ could not vanish there because the permuted coefficient word contains a one. This would give (1). The gcd condition simultaneously covers every auxiliary characteristic.

## The same bound with cyclic rank error

The equality in (1) can fail and still force the full bound $M(P)>2^{1/4}$. For any residue word $v$ of length $m$, define its cyclic rank to be the dimension of the linear span of all its cyclic shifts over $\mathbb F_\ell$. Suppose the off-center condition $(u-1)d+2b\ne0$ holds and the discrepancy word
~~~math
                   E_j=a_{uj+b}-\lambda a_j\pmod\ell
~~~
has cyclic rank at most $m/48$, still with $\lambda\ne0$. Then $M(P)>2^{1/4}$. Equivalently, for every winning polynomial at a first drop, each of these discrepancies has **more than $m/48$ independent cyclic shifts**. This condition measures linear dependence among all the shifts and permits errors at many individual coefficients.

To prove it, let $f:j\mapsto uj+b$ act by moving entries forward to their new positions, and let $R:j\mapsto d-j$. Affine permutations preserve cyclic rank because they conjugate the cyclic shift group to itself. Thus $D=f(a)-\lambda^{-1}a$ has the same cyclic rank $t$ as $E$ since $f(E)=-\lambda D$. Now $R'=fRf^{-1}$ fixes $f(a)$ and $R$ fixes $a$, so $(R'R-I)a=\lambda(I-R')D$ has cyclic rank at most $2t$. Here $R'R$ is translation by $s=(u-1)d+2b$. Identify words with $\mathbb F_\ell[T]/(T^m-1)$. The cyclic rank of a word is the rank of multiplication by it. Multiplication by $T^s-1$ has nullity $\gcd(s,m)=h$, taking $s$ modulo $m$. Consequently multiplication by $(T^s-1)\bar P$ has rank at least $\operatorname{rank}(\bar P)-h$. We obtain
~~~math
             r=m-\operatorname{rank}(\bar P)\ge m-h-2t\ge 5m/8.
~~~
For $\ell=3$ use (2) with $v=1$ and for $\ell\ge5$ use $v=0$. These give strict lower bounds $((5/4)\log3-\log2)/3$ and $(5/8)\log5-\log2$, respectively, both greater than $(\log2)/4$.

For $\ell=2$ use $W(X)=(1-X)^2(1+X)^2(1+X^2)$. All five factors of $W(T^m)$ are divisible by $T^m-1$ in characteristic two. On the unit circle let $v=|1-X^2|^2\in[0,4]$. Then $|W(X)|=v\sqrt{4-v}\le16/(3\sqrt3)$, maximized at $v=8/3$. The maximum modulus principle applied to the degree-six polynomial and its reverse bounds $|W(z)|$ by this same constant times $\max(1,|z|)^6$. The resultant is nonzero since all zeros are torsion. The lower divisibility and upper size estimates imply
~~~math
        6m\log M(P)\ge 5r\log2-d\log(16/(3\sqrt3)).
~~~
Using $r\ge5m/8$ and $d<m$, the right side is greater than $(3m/2)\log2$, since $3^{12}=531441>524288=2^{19}$. This proves the claimed bound at two as well.

In fact the rank argument works with any nonzero scalar $\lambda$ in $\overline{\mathbb F}_\ell$, using cyclic rank over that field. The binomial gcd degree of the original polynomial is unchanged by this scalar extension. At $m=d+1$, for a first-drop winner the ordinary decimations $(a_{uj})_j$ and $(a_{vj})_j$, for *every* two distinct units $u,v\bmod m$, therefore have difference of cyclic rank greater than $m/48$ even after rescaling one by any nonzero scalar. Permuting all positions by multiplication by $v^{-1}$ reduces this assertion to the tested permutation with unit $uv^{-1}\ne1$ and $b=0$.

## Rank as the log measure tends to zero

Put $H=\log M(P)$ and $L=\log(1/H)>2$. For any auxiliary prime $\ell$ choose the largest $\ell^v\le1/(HL)$. Then $(v+1)\log\ell>L-\log L$. Inequality (2) gives, uniformly in all the degrees, odd padded lengths and primes,
~~~math
          \frac{r}{m}\le\frac{\log 2+1/L}{L-\log L},\qquad
          \frac{t}{m}\ge
          \frac12\left(1-\frac{h}{m}-\frac{\log 2+1/L}{L-\log L}\right).
~~~
In particular a sequence with $H\to0$ requires at least $(1/3-o(1))m$ independent shifts at every off-center discrepancy, and $(1/2-o(1))m$ when the length is prime.

Suppose in addition that $\ell^z\equiv-1\bmod m$ for some $z\ge1$ and $\lambda\in\mathbb F_\ell^\times$. The factor $1/2$ in the last inequality may then be replaced by one. Indeed $m$ is prime to $\ell$, so the cyclic rank of a word is the number of nonzero evaluations at the $m$th roots of unity, by Fourier diagonalization. The word $D$ from the preceding proof has coefficients in $\mathbb F_\ell$. Its zero set on those roots is stable under inversion by Frobenius. Reflection $R'$ in the coefficients acts as inversion on frequencies followed by multiplication by a monomial, preserving this zero set. Thus $(I-R')D$ has cyclic rank at most $t$ rather than $2t$. This gives $m-h-r\le t$. At prime padded lengths this forces the relative rank to tend to one along gapless inputs whenever the stated Frobenius condition holds.

## A centered binary symmetry at prime length

There is also an estimate for centered changes of indices. Let $m=d+1$ be an odd prime and $c=d/2$. Suppose the centered binary word $w_j=a_{c+j}\bmod2$ is invariant under multiplication by a subgroup $G\subseteq(\mathbb Z/m)^\times$ of index $I$, with $2\bmod m$ in $G$. Then
~~~math
 \log M(P)\ \ge\
 \min\left(\frac{d}{m}\frac{\log2}{I\,2^I},\
           \frac{d}{m}\frac{\log2}{4}\right).
~~~
In particular bounded index gives a positive exponential subset-sum rate uniformly in the degree. If the subgroup is the whole unit group, every such candidate of degree $d\ge56$ is excluded from a first drop.

To see this, let $\zeta$ be a primitive $m$th root in $\overline{\mathbb F}_2$ and use $v_i=\sum_j w_j\zeta^{ij}$. Invariance gives $v_{ui}=v_i$ for $u\in G$. In particular $v_i^2=v_{2i}=v_i$, so all readings are zero or one. A zero at a nonzero $i$ gives at least $d/I$ roots of $\bar P$ among the primitive $m$th roots. The shift of the coefficients by $c$ only multiplies each Fourier reading by a unit. Apply (2) with $\ell=2$ and $v=I$.

If all $v_i=1$ for $i\ne0$, Fourier inversion makes all $w_j$ at $j\ne0$ equal. This also follows by permuting the nonzero Fourier indices and using invertibility of the transform. The common value is one by monicity. The same constant-word alternative always holds for the full subgroup, directly by transitivity of the coefficient action. With middle coefficient one, $\bar P=(T^m-1)/(T-1)$ and (2) with $r=d$ gives the stated lower bound. With middle coefficient zero, multiplication by $1-T$ shows that $\bar P$ divides $(1-T^c)(1-T^{c+1})$ modulo two. Use
~~~math
       (1-X^4)=(1-X)(1+X)(1+X^2).
~~~
In the product of this identity at $X=T^c,T^{c+1}$, group the corresponding factors from the two identities. Each of the three resulting factors is divisible by $\bar P$ modulo two. The integer resultant has absolute value at least $2^{3d}$ and at most $4^d M(P)^{4(2c+1)}$. This proves the second lower bound. For $d\ge56$, $(d/m)(\log2)/4>\log(1.1763)$.

## Ordinary subset sums in the prime field

In the short-prefix regime this is a test on the recurrence recovered from the ordinary subset-sum endpoints. Specifically put $n=\lceil\log_2 p\rceil$, $b_0=\lfloor\log_2 n\rfloor$, and let $Y_w(x)$ count the distinct sums of subsets of the first $w$ powers of $x$ modulo $p$. Assume $\operatorname{ord}_p x\ge n$ and $Y_{b_0}(x)\le e^{b_0/4}$. At every sufficiently large prime the marked recurrence has degree $d<b_0$ and log measure at most $(\log2)/2$. If it is reciprocal and meets the off-center test with cyclic rank error at most $m/48$ at any auxiliary prime, then
~~~math
                                Y_n(x)>1.1878^n .
~~~
Indeed, a nonzero binary difference at the native unit has norm of absolute value at most $n^d M(P)^{n-1}<p$ at these parameters. Hence distinct native word values survive reduction. The native Gaussian estimate gives the displayed strict bound since $M(P)>1.188$. More generally in the centered prime-length class at bounded index $I$, the same Gaussian estimate $\smash{Y_n^2\ge[\Theta(1/2)/\Theta(M(P)^4/2)]^n}$, where $\Theta(t)=\sum_{j\in\mathbb Z}e^{-t j^2}$, gives a base greater than one depending only on the index bound. The original recurrence can be obtained from additions of ordinary endpoints before testing any coefficient symmetry. A general mechanism forcing one of the symmetries is unknown. [Recovery from ordinary endpoint additions](recovering-the-parity-recurrence-from-additions-of-ordinary-words.md) · [Gaussian bound and benchmark constants](../2026-12-15/which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md#comparing-exponential-growth-with-an-explicit-remainder)
