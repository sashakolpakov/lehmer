# Compressing many separated blocks in a binary collision

A signed relation can contain arbitrarily many terms and still certify exponential growth of the original binary subset sums. One explicit test uses just two residue classes modulo a stride. A second test groups consecutive occupied sites into packets and computes a bivariate gcd. Both tests concern **individual reciprocal factors**. They allow arbitrary complementary factors in the collision word.

## Two residue classes with arbitrarily many sites

Let $W(X)=A(X^b)+X^jB(X^b)$ with $b\ge2$, $j>0$, $\gcd(b,j)=1$ and nonzero coprime integral $A,B$. Write $C^-(Y)=C(1/Y)$ and set
```math
 R(Y)=A(Y)A^-(Y)-B(Y)B^-(Y),\qquad
 D=\max(\deg A,\deg B),\qquad U=\|A\|_1^2+\|B\|_1^2 .
```
Every **nonreciprocal** $W$ in this two-class setting satisfies $R\ne0$. Indeed if $AA^-=BB^-$, coprimality in $\mathbb Q[Y,Y^{-1}]$ gives $A\mid B^-$ and $B^-\mid A$, the latter since $B^-$ and $A^-$ are coprime. Thus $B=uY^eA^-$ for a rational scalar $u$, and the identity forces $u=\pm1$. It follows that $W(X)=uX^{j+be}W(1/X)$. More generally $R\ne0$ alone suffices, including when it follows from different parities of the coefficient costs by evaluation at one. If $x$ is a nontorsion algebraic unit with reciprocal minimal polynomial dividing $W$ and $R\ne0$, then
```math
       d=[\mathbb Q(x):\mathbb Q]\le2D,\qquad
       b\log M(x)\le\log U.                                           \tag{1}
```
Indeed $y=x^b$ satisfies $R(y)=0$, by multiplying the equations at $x$ and $x^{-1}$. Coprimality gives $B(y)\ne0$. Since $x^j=-A(y)/B(y)\in\mathbb Q(y)$ and $\gcd(b,j)=1$, Bézout gives $\mathbb Q(x)=\mathbb Q(y)$. Thus $\log M(y)=b\log M(x)$, and $Y^DR(Y)$ has degree at most $2D$ and coefficient length at most $U$. This proves (1). The same proof applies after a common monomial shift of $W$.

For arbitrary $g=\gcd(b,j)$ the relevant stride is $b/g$. Apply (1) to $x^g$ and the coprime exponents $b/g,j/g$. A reciprocal $x$ has a reciprocal $x^g$, by restricting an embedding that sends $x$ to $x^{-1}$. Also $\log M(x^g)\ge\log M(x)$ since $[\mathbb Q(x):\mathbb Q(x^g)]\le g$. Thus $d\le2gD$, $(b/g)\log M(x)\le\log U$, and the exclusion threshold below uses $b/g$ at the same $2D$. If the rows have a common factor, (1) still applies individually when $A(y)B(y)\ne0$ and $R\ne0$, because these conditions suffice in its proof.

For $n\ge2$ put
```math
 v(n)=\min\!\left(\{\log((1+\sqrt5)/2)\}
     \cup\left\{ \tfrac14(\log\log i/\log i)^3:3\le i\le n\right\}\right).
```
Every nontorsion algebraic unit of degree between two and $n$ has logarithmic measure at least $v(n)$. In degree two its real exterior root has modulus at least the golden ratio, by its integer trace and unit norm. An imaginary quadratic unit is torsion. In higher degrees use Voutier. For $n\ge2$ one has $v(n)\ge10^{-4}/\log^3(3n)$ since $(\log\log3)^3/4>10^{-4}$. [Voutier's effective bound](https://doi.org/10.4064/aa-74-1-81-95)

Consequently $`b\,v(2D)>\log U`$ eliminates every reciprocal nontorsion unit factor, with no restriction on the number of terms. A constant nonzero $R$ eliminates them immediately. For arbitrary signed packets of degrees at most $D$, the explicit cutoff on $b$ is $O(\log^4(3D))$. The earlier residue-class comparison applies to a cyclotomic multiple of the marked factor with boundedly many residue classes. Here the two evaluations recover a power in the same number field. [Earlier residue-class comparison](../../research/lehmer-mahler-measure/a-gap-for-arbitrarily-spaced-residue-classes.md)

For example, for any $k\ge2$ take $A=1+Y+\cdots+Y^{k-1}-Y^k$, $B=-Y^{k+1}$ and $j=1$. Then $R\ne0$ since $AA^-$ has nonzero extreme coefficients. This gives $k+2$ distinct sites, a nonreciprocal dense row and one displaced site. The exact screen is $`b\,v(2k+2)>\log((k+1)^2+1)`$ and the conclusion holds for every $b$ above it.

Fix $k\ge3$ and any such $b$. Here $W(1)=k-2>0$ and the leading coefficient is negative, so $W$ has a real root $x>1$. This supplies examples at the original width for a positive proportion of primes in every sufficiently large dyad. Indeed completely split primes of the fixed normal closure of $\mathbb Q(x)$ have positive density there. For $X<p<2X$ discard all primes dividing any nonzero $N_{\mathbb Q(x)/\mathbb Q}(x^e-1)$ with $e\le\lceil\log_2(2X)\rceil$. The logarithm of their product is $O_x(\log^2 X)$ by the archimedean norm bound. Hence only $O_x(\log X)$ dyadic primes are discarded. The remaining scalar reductions have the required order, and the fixed supporting span eventually fits at the original width. For instance $k=4,b=32768$ satisfy the numerical screen since $32768v(10)>5.13>\log26$. [Dyadic splitting and order estimates](which-divisor-sets-can-occur-at-the-original-binary-width.md#many-gcds-on-primes-at-the-prescribed-width)

There are also examples where the *minimum* relation weight at the designated native width is unbounded. Let $q=2^\ell-1$ with $\ell\ge1$, let $b\ge2$ be a power of two, and take $A=1+Y+\cdots+Y^q$, $B=A-2$, $j=1$. Coprimality follows from $A-B=2$, and $R(1)\ne0$. For each $q$ one can choose $b$ above the numerical screen. Here $N=bq+1$ and
```math
    W(X)\equiv(1+X)(1+X^b)^q\equiv(1+X)^N\pmod2,\qquad
    W(1)=2(q+1)-2\equiv2\pmod4.
```
Thus $W(X+1)$ is Eisenstein at two. At width $n=N+1$, any nonzero signed multiple has the same degree as $W$ and equals $W$ up to sign. The minimum is exactly $k=2(q+1)$. For each assignment to the other $n-k$ positions the signed relation identifies one pair of distinct words, with the two members fixed on its support. These pairs are disjoint and account for every equality. Hence the exact native binary count is $2^n(1-2^{-k})$. This minimum is asserted at width $n$.

## A growing number of residue classes

Suppose $W(X)=F(X^b,X^j)$, where $F\in\mathbb Z[Y,Z]$ has degree at most $D$ in $Y$, degree $w\ge1$ in $Z$, and nonzero constant and leading $Z$ coefficients. A common translation of exponents can be removed first. Let $L$ be the sum of the absolute coefficients of $F$. For $D\ge1$, compute
```math
             J_0(Y)=\mathop{\mathrm{Res}}_Z
                  (F(Y,Z),Z^w F(1/Y,1/Z)).
```
Assume $J_0\ne0$ and at least one $Z$ coefficient of $F$ survives at $y=x^b$. Let $x$ again be a reciprocal nontorsion algebraic unit, initially with $\gcd(b,j)=1$. Then $J_0(y)=0$ and
```math
 d_y=[\mathbb Q(y):\mathbb Q]\le2wD,\qquad
 H(y)=\log M(y)\le2w\log L .
```
The degree estimate is the Sylvester span bound. On $|Y|=1$ the $2w$ rows have Euclidean norms at most $L$, so Hadamard bounds $|J_0(Y)|$ by $L^{2w}$. Integration bounds the measure of every factor. Since $x^j$ is a root of a surviving polynomial of degree at most $w$ over $\mathbb Q(y)$, Bézout gives $e=[\mathbb Q(x):\mathbb Q(y)]\le w$. Now $b H(x)=e H(y)$ and $d_x\le2w^2D$. We obtain an exclusion test and its stronger version when the stride has no prime factor at most $w$:
```math
 \begin{aligned}
  b\,v(2w^2D)>2w^2\log L
    &\quad\Longrightarrow\quad\text{no such mark},
  \\ b\,v(2wD)>2w\log L,\quad \gcd(b,w!)=1
    &\quad\Longrightarrow\quad\text{no such mark}.
 \end{aligned}
```
For the second line put $u=N_{\mathbb Q(x)/\mathbb Q(y)}x$. Then $u^b=y^e$. Since $\gcd(b,e)=1$, integers $h,k$ with $he+kb=1$ give $(u^h y^k)^b=y$. This root of $y$ generates $\mathbb Q(y)$ and is a nontorsion algebraic unit, so $`H(y)\ge b\,v(2wD)`$. For arbitrary $b,j$ apply either test with $b/\gcd(b,j)$ to $x^{\gcd(b,j)}$, as above. This test only requires horizontal coefficient survival, which is automatic when those coefficients are coprime over $\mathbb Q[Y]$. An irreducible Laurent polynomial $F$ of positive $Z$ width that is not proportional to its simultaneous reversal up to a Laurent monomial always has $J_0\ne0$. This follows by primitivity and Gauss's lemma.

For a family with many occupied sites in both directions take $k,w\ge2$ and
```math
 \begin{aligned}
 C(Y)&=(1+Y)(1+Y^2+\cdots+Y^{2k-2}-Y^{2k}),
 \\ F(Y,Z)&=Z^w-C(Y)(1+Z+\cdots+Z^{w-1}).
 \end{aligned}
```
The second factor defining $C$ is $k-1$ at $Y=-1$. Thus $F$ is Eisenstein at $Y+1$ as a polynomial in $Z$. Its top coefficient is one and its bottom coefficient is nonmonomial, excluding reciprocal association. For $j=1$ and prime $b>w$, $W$ has exactly $1+(2k+2)w$ distinct signed sites. It has a root greater than one since $W(1)<0$ and its leading coefficient is positive. With $k=w$ a prime $b$ between $w\log^5 w$ and $2w\log^5 w$ passes the rough-stride test for all sufficiently large $w$. The width is $O(w^2\log^5 w)$. The earlier dyadic argument realizes each fixed example at eligible prime multipliers, where the binary lower bound below applies.

## A resultant for any number of packets

Let $W(X)=\sum_{i=1}^t X^{s_i}A_i(X)$ have disjoint ordered packets with nonzero ends. Write $0=s_1<\cdots<s_t=m$, $D=\max(1,\max_i\deg A_i)$ and $N=\deg W$. Let $k=t-2\ge0$. For any integer $H\ge1$, simultaneous pigeonholing supplies integers
```math
 1\le q\le H^k,\qquad 0\le p_i\le q,\qquad
 r_i=q s_i-m p_i,\qquad |r_i|\le m/H .
```
Use $p_1=0,p_t=q$. For $k>0$ subdivide the unit $k$-cube into $H^k$ boxes and compare two of the first $H^k+1$ multiples of $(s_i/m)_{1<i<t}$. For $k=0$ take $q=1$ and both remainders zero. Define
```math
 F(T,Y)=\sum_i T^{r_i}A_i(T^q)Y^{p_i},\quad
 G(T,Y)=Y^qF(1/T,1/Y),\quad J(T)=\mathop{\mathrm{Res}}_Y(F,G).
```
Both polynomials in $Y$ have degree $q$ and nonzero constant term over $\mathbb Q(T)$. Sites in the same $Y$ coefficient have distinct $T$ exponents. Thus $J=0$ precisely when the two polynomials have a common factor of positive $Y$ degree. Otherwise each reciprocal irreducible factor of $W$ satisfies
```math
               d\le2(qD+2m/H).                                      \tag{2}
```
For two packets use $d\le 2D$. To prove this, let $\zeta^q=1$. Replacing $T$ by $\zeta T$ in both inputs replaces $Y$ by $\zeta^{-m}Y$. For $G$ the additional factor $\zeta^{mq}$ is one. The resultant is multiplied by $(\zeta^{-m})^{q^2}=1$. Therefore $J$ is a Laurent polynomial in $T^q$. The $T$ exponents in $F$ occupy an interval of width at most $qD+2m/H$, and those in $G$ its reflection. Each Sylvester term uses $q$ coefficients from each. The span of $J$ divided by $q$ is at most the right side of (2). At $z^q=x$ one has $F(z,z^m)=W(x)=0$ and $G(z,z^m)=z^{mq}W(x^{-1})=0$. Thus $x$ is a root of this compressed resultant after a monomial shift.

For a check where the symmetry in $T$ matters, take $W(X)=1+X^{10}+X^{21}-X^{31}$, $q=3$ and $(p_i)=(0,1,2,3)$. Then $F=1+T^{-1}Y+TY^2-Y^3$ and $J=-8(T^3+T^{-3})$. The physical resultant after clearing its monomial is $-8(X^2+1)$, even though neither middle coefficient of $F$ is a function of $T^3$. This rules out all reciprocal nontorsion factors at this finite width.

Let $g$ be the physical distance from the first site of the last packet to the last site of the preceding packet. If the last packet survives at $x$ and $g>D$, then
```math
                  (g-D)h(x)\le 2\log L,\qquad L=\|W\|_1,             \tag{3}
```
where $h$ is absolute logarithmic height. At an embedding with $|x|>1$, the equation gives $|x|^g |A_t(x)|\le L$. Summing there gives $g h(x)\le\log L+h(A_t(x)^{-1})$ for an algebraic unit $x$. The last height equals $h(A_t(x))\le D h(x)+\log L$. Reflection gives the same bound at the first gap if the reflected first packet survives at $x^{-1}$. If the packet vanishes, its individual degree bounds $d$ by $D$. For an irredundant signed return, meaning that no proper nonempty signed subsum with the given signs vanishes, all proper packets survive. For a general word one can instead test its end packets for a common factor with $W$ or run the test separately on its irredundant vanishing subsums.

For prescribed packets, $J\ne0$ and (2)–(3) exclude every reciprocal nontorsion unit mark with the surviving endpoint as soon as
```math
          \frac{4(qD+2m/H)\log L}{g-D}\lt v(N).                        \tag{4}
```
If both endpoints survive, either endpoint gap may be used. The actual span of $J$ divided by $q$ can replace the upper bound in (2).

## Finding the packets with growing arity

Start with a signed word on $b\ge2$ sites spanning $N$. The following deterministic selection gives one pair of bivariate polynomials to test. Put
```math
 \epsilon_b=\frac1{2\,4^{b-2}(b-1)!}.
```
Assume $N^{\epsilon_b}\ge16$. Start with $b$ singletons and $\delta=1$. At a stage with $t\ge2$ packets we maintain $D\le N^{1-\delta}$. Stop if either endpoint gap is at least
```math
                  C=N^{1-\delta/(2(t-1))}.
```
If both gaps are smaller, merge the first two packets and replace $\delta$ by $\delta/(4(t-1))$. The new maximum packet degree is at most $2D+C\le3C\le N^{1-\delta/(4(t-1))}$, with $\delta$ here denoting the old value. For this last inequality at an actual merge $t\ge3$ and $\delta/(4(t-1))\ge\epsilon_b$. The stages have $\delta=(t-1)!/(4^{b-t}(b-1)!)$. At two packets the gap is at least $N-2D\ge C$, so the process stops. Throughout, $m\ge N-D\ge N/2$.

At the stopping stage choose $H=\lfloor(m/D)^{1/(t-1)}\rfloor$ and any approximation from the preceding construction. One has $H\ge (m/D)^{1/(t-1)}/2$, and (2) is at most $10 N^{1-\delta/(t-1)}$. Since $g\ge C$ and $D\le g/2$, equations (2)–(3) imply
```math
      J\ne0 \quad\Longrightarrow\quad
      \log M(x)\le 40\log L\,N^{-\epsilon_b}                          \tag{5}
```
for each reciprocal nontorsion unit mark with surviving endpoint. The test $J\ne0$ eliminates every such mark whenever the right hand side is below $v(N)$. Equivalently the two bivariate polynomials **must share a factor** whenever such a mark survives and the numerical inequality holds. This is an obstruction at every input passing the test, regardless of how small the factor is relative to the host.

The usable range includes growing arity. Fix $\eta>0$. If
```math
       b\le (1-\eta)\frac{\log\log N}{\log\log\log N}
```
and $N$ is sufficiently large, then $\log(1/\epsilon_b)\le(1-\eta+o(1))\log\log N$. Hence $N^{\epsilon_b}\ge\exp((\log N)^{\eta+o(1)})$. For signed words $L=b$, which makes (5) strictly smaller than $v(N)$. The exact finite test (4) often reaches much smaller widths. An identically zero resultant leaves an exceptional family, and no bound here makes that family finite.

## Consequence at the original prime width

At a prime $p$ take $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$ and a multiplier of order at least $\lceil\log_2p\rceil$. Suppose it has a signed return of degree $N<a$ certified by the two-residue test, by the growing-residue test with a surviving coefficient, or by (4) with the endpoint surviving at the multiplier. For all sufficiently large $p$, choose a monic irreducible factor of that word carrying the mark modulo $p$. It is a unit. A cyclotomic factor of degree below $a$ would give order at most $2a^2$. The indicated test excludes reciprocal nontorsion factors, as survival modulo $p$ implies survival of the lifted packet. Smyth gives $M(x)\ge\theta$ for the lifted root, where $\theta$ is the real root of $T^3-T-1$. The norm bound $a^a(\sqrt a)^a<p$ transfers every original-width equality, and the binary Gram bound gives
```math
              |S_a|\ge\exp\big(a(1-\theta^{-2})/2\big).
```
In fact the claimed rate holds for the same tests through physical span $N\le\log p$, even if the relation is longer than the binary prefix. A smaller rate would give an original-width collision and a nontorsion mark of degree $d<a$ as above. Its binary equalities lift, so its logarithmic measure $H$ is less than $\log\theta$ by the Gram bound. The word of span $N$ then satisfies $|N_{\mathbb Q(x)/\mathbb Q}W(x)|\le(1+\log p)^a e^{NH}<p$ for all sufficiently large primes. Thus this longer word vanishes at the mark as well, and the relevant test rules out its required reciprocity. In particular the same absolute exponent works for the two-residue families with arbitrarily many sites. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169) · [Natural-width transfer and binary Gram estimate](a-small-factor-of-a-seven-term-signed-word-forces-exact-reciprocity.md#recovering-the-seven-coefficients)
