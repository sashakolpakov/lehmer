# The exact binary count at all but one prime root of a residue

For a prime $p$ put $n=\lceil\log_2 p\rceil$ and $a=\lfloor\log_2 n\rfloor$. Let $V_w(x)$ be the set of ordinary subset sums of $1,x,\ldots,x^{w-1}$ in the additive group of the prime field, with the empty sum included, and put $Y_w(x)=|V_w(x)|$. Fix a residue $z$ of order at least $n$ and a prime $q\le a$ such that $x^q=z$ has $q$ distinct roots in the prime field. Write $a=qu+v$, $0\le v<q$.

**At every sufficiently large prime, if $q>(\log(2a))^4$, all but at most one of these roots have exactly**

~~~math
                Y_a(x)=Y_u(z)^{q-v}Y_{u+1}(z)^v.                       \tag{1}
~~~

The right side is an upper bound for every root, including the possible exception. In particular the larger count at *any two distinct roots* is the displayed integer. If any one of the residue classes of positions modulo $q$ already has a collision, (1) holds at **every** root. Otherwise at least $q-1$ roots have all $2^a$ binary sums distinct. These conclusions concern the partition of labeled words as well as its size. They hold simultaneously for all the indicated primes $q$ and centers $z$.

For example, at width $a=8q$ the sharp lower bound for the larger count at two roots is $88^q$, over all sufficiently large prime strides. At widths $8q+v$ the exact sharp lower bound is

~~~math
            \min\{88^{q-v}143^v,\ 90^{q-v}134^v\}.                    \tag{2}
~~~

The two pairs come from different algebraic units. Each minimum occurs in a prime field whose *natural* width is the prescribed $a$, with all roots having order in $(\sqrt p,(p-1)/2]$.

## Lifting a collision at a root

The proof also gives a version for a composite index $Q\le a$ all of whose prime divisors exceed $(\log(2a))^4$. Assume the full set of $Q$ roots of $x^Q=z$ exists. If there are any colliding roots, they form precisely **one coset of the subgroup of order $s$** for a divisor $s\mid Q$. On that coset the labeled partition is the product of the partitions in the exponent classes modulo $s$, evaluated at the common $`s`$th power of the roots. Every root outside the coset is injective on binary words. In particular at most $Q/\ell$ roots can fall short of the $Q$-class product, where $\ell$ is the smallest prime divisor of $Q$.

Fix one reduction map at a place of the algebraic closure above $p$. A colliding root $x$ has an algebraic lift $\beta$ that is a root of a signed word difference, trimmed to be monic with unit constant term. Indeed one irreducible factor vanishes at $x$ modulo $p$ and one of its roots reduces to $x$ at the chosen place. The lift has degree $d<a$ and logarithmic Mahler measure $H\le(\log a)/2$ by the coefficient two-norm. It is nontorsion since its reduction has order at least $n$, whereas a root of unity of degree below $a$ has order at most $2a^2$. Its signed relations at width $a$ agree exactly with those at $x$. The absolute norm of a nonzero difference is at most $a^d e^{(a-1)H}<p$. [Signed-word transfer](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

Any two such lifts $\beta_i$ have the same $`Q`$th power in characteristic zero. If the powers differed, their difference would have nonzero integer norm in $\mathbb Q(\beta_1,\beta_2)$ divisible by $p$. Its log absolute value is at most

~~~math
 d_1d_2\log 2+Q(d_2 H_1+d_1 H_2)
       \le a^2\log 2+Qa\log a<\log p .
~~~

The inequalities use the bound for each embedding and the definition of the natural width. Denote the common power by $\gamma$ and put $K=\mathbb Q(\gamma)$.

No colliding lift can contain a primitive $`\ell`$th root of unity in its field for a prime divisor $\ell$ of $Q$. To see this, take $E=\mathbb Q(\zeta_\ell)$ and $D=[E(\beta):E]$. Only $\ell$ ramifies in $E$, so the relative Dobrowolski bound for abelian extensions with a bounded number of ramified primes applies uniformly. It gives $h(\beta)\ge(c/D)(\log\log(5D)/\log(2D))^3$, with $h$ the absolute logarithmic height and $c>0$ absolute. If $E\subset\mathbb Q(\beta)$, then $d=(\ell-1)D$. The ratio $\log(2D)/\log\log(5D)$ is increasing for $D\ge1$. Thus

~~~math
 H=d h(\beta)\ge c(\ell-1)
         \left(\frac{\log\log(5a)}{\log(2a)}\right)^3.
~~~

For $\ell>(\log(2a))^4$ this exceeds $(\log a)/2$ at all sufficiently large $a$. [Amoroso and Zannier, Theorem 1.1 bis, p. 725](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0.pdf#page=16)

## Identifying the coset and its entire partition

Start with $s=Q$, $\delta=\gamma$. All colliding lifts satisfy $\beta^s=\delta$, with $K=\mathbb Q(\delta)$. If $T^s-\delta$ is reducible over $K$, some prime $\ell\mid s$ satisfies $\delta=b^\ell$ with $b\in K$. Here $s$ is odd. For completeness, if there is no such prime, build a tower of radicals along the prime factors of $s$. At an intermediate exponent $t$, full degree gives norm $\delta$ for a chosen $`t`$th root since $t$ is odd. If that root were an $`\ell`$th power in the intermediate field its norm would make $\delta$ one in $K$. For prime $\ell$, a root of degree $e<\ell$ gives an $`\ell`$th root in the base field by taking the relative norm and using Bézout on $e,\ell$. Each next extension thus has the full prime degree, proving irreducibility.

For every colliding lift, $\beta^{s/\ell}/b$ is an $`\ell`$th root of unity lying in $\mathbb Q(\beta)$. The preceding exclusion forces it to be one. Replace $(s,\delta)$ by $(s/\ell,b)$. The field is still $K$ since $b\in K$ and $b^\ell=\delta$. This process ends with an irreducible $T^s-\delta$, possibly linear. Its $s$ roots are conjugate over $K$, and they reduce to distinct members of the original fiber since $p\nmid Q$ and all are units. A collision at the initial lift holds at each conjugate, and the norm bound transfers each entire labeled partition. Every colliding lift must belong to this list.

The elements $1,\beta,\ldots,\beta^{s-1}$ are independent over $K$. A signed difference written as $\sum_{i<s}\beta^i D_i(\delta)$ therefore vanishes exactly when each $D_i(\delta)$ vanishes. Reducing these individual equalities is exact by the width-$`a`$ transfer applied to one exponent class at a time. This proves the coset assertion.

For each of the original $Q$ roots the count is bounded above by the product of the $Q$ individual class sizes. If this product is below $2^a$, there is a collision within a class and it persists at *every* root. Thus $s=Q$ and the product is exact. If the product is $2^a$, a proper colliding coset has $s\le Q/\ell$ members. For prime $Q=q$ this is at most one.

The partition also determines how many positions one can retain with all their subset sums distinct. On any root giving the full $Q$-class product, this maximum is the *sum* of the corresponding maxima in the $Q$ classes. A choice is admissible precisely when it is admissible in every class. The product formula likewise determines the largest probability of an endpoint under independent fair bits, by multiplying the largest probabilities in the classes.

A fixed small stride can behave differently. Take the real plastic number $\theta$ with $\theta^3=\theta+1$, set $z=\theta^3>2$, and let $\zeta$ be a primitive cube root of unity. The base $z$ has distinct binary sums at every width by geometric domination. The untwisted cube root $\theta$ has a collision at width four. Both other roots $b=\zeta^{\pm1}\theta$ satisfy $b^7+b^6+b^5-b^4-b^3+1=0$, obtained by multiplying $b^2+b(b^3-1)+(b^3-1)^2=0$ by $b+1$. Thus all three roots have collisions by width eight despite complete independence in each class. At large split primes the same example works at the natural width, since the norms of nonzero base differences are smaller than $p$. The fixed-field split primes of small order can be removed by the resultant estimate below.

## A finite minimum attained at the prescribed prime width

Let $Q$ be as above and write $a=Qu+v$. Among a full set of $Q$ roots, the median count equals the $Q$-class product. Its least possible value over the eligible centers and all primes of natural width $a$ is exactly

~~~math
         \min_{\alpha}Y_u(\alpha)^{Q-v}Y_{u+1}(\alpha)^v,              \tag{3}
~~~

where $\alpha$ runs over nontorsion algebraic units. For prime $Q$ one may use the second smallest count. The same minimum holds if all the roots must have orders greater than $\sqrt p$ and at most $(p-1)/2$. For each sufficiently large $a$ these equalities hold for every permitted $Q$. For fixed $u$ this removes all dependence on the algebraic degree in computing (3).

The minimum is a finite calculation. Include the value $2^a$, then factor every nonzero signed difference of width at most $u+1$, after trimming its ends. At each noncyclotomic irreducible factor count both sets of remainders of binary words. If $v=0$ only width $u$ is needed. A source reducing either required count supplies such a factor. Conversely an eligible center with a collision at a required width has an exact nontorsion lift by the transfer above. This proves the lower bound in (3).

For attainment choose a minimizing factor $P$ and a root $\alpha$. Write $d=\deg P\le u$, $H=\log M(P)\le(\log(u+1))/2$. If the full count is the minimum, use $\alpha=2+\sqrt3$ instead, with degree two and fixed measure. Set $X=2^{2^a}$. Every prime in $(X,2X]$ has natural width $a$. Use the splitting field $L$ of $P(T^{2Q})$, which contains the $`2Q`$th roots of unity and $`2Q`$th roots of all the conjugates of $\alpha$. Its degree is at most $d!(2Q)^{d+1}$. Only primes dividing $`2Q\mathop{\mathrm{disc}}(P)`$ ramify. The determinant bound on the power basis gives $`\log|\mathop{\mathrm{disc}}(P)|\le d\log d+(2d-2)H`$.

Here $u\le a/(\log(2a))^4$, so $[L:\mathbb Q]=\exp(o(a))$ uniformly. Also $`\log|\mathop{\mathrm{disc}}(L)|=\exp(o(a))`$ as an upper bound. For an elementary check, build the splitting field of $P$ by adjoining its roots one at a time. Each relative different divides the ideal generated by the derivative of the corresponding minimal polynomial at the root, which in turn divides $P'$ there. The resulting increment in logarithmic root discriminant is at most $`\log|\mathop{\mathrm{disc}}(P)|`$ at each step. In the radical and cyclotomic steps the same argument with $T^{2Q}-\alpha_i$ and $T^{2Q}-1$ costs at most $\log(2Q)$ per step because the roots are units.

Uniform normal-field Chebotarev gives $\gg X/([L:\mathbb Q]\log X)$ completely split primes in the dyad. To check the uniformity, both the degree and the log discriminant are $(\log X)^{o(1)}$. A possible exceptional zero within $`1/(4\log|\mathop{\mathrm{disc}}(L)|)`$ of one descends to a quadratic subfield, whose conductor is bounded by $`8\mathop{\mathrm{rad}}|2Q\mathop{\mathrm{disc}}(P)|=\exp(o(a))`$. The effective quadratic zero bound then gives $1-\beta\ge(\log X)^{-o(1)}$. An exceptional zero farther from one also gives a negligible term. The error term in the unconditional prime count at $X$ and $2X$ is $o(X/([L:\mathbb Q]\log X))$. [Effective normal-field count and Stark bounds, equations (1-2) and (1-4)](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf#page=2) · [Quadratic descent for a normal field](../2026-12-09/sieving-the-prime-norm-of-a-difference-at-the-critical-radical-width.md)

Remove primes where any reduction of $\alpha$ has order at most $J=\lfloor\sqrt X/\log X\rfloor$. These divide the product of the nonzero resultants with $T^j-1$ for $1\le j\le J$. Its log size is at most $Jd\log2+HJ(J+1)/2$, so this removes $o(X/([L:\mathbb Q]\log X))$ primes. To exclude orders between $J$ and $\sqrt{2X}$, cover that range by $O(\log\log X)$ intervals $(y,2y]$ with $y\le\sqrt{2X}$. Ford's shifted-prime divisor bound and his bound for divisors in $(y,2y]$ remove at most $X/(\log X)^{1+\delta-o(1)}$ primes for an absolute $\delta>0$. This is again smaller than the split-prime count. [Ford, Corollary 2 and Theorem 6](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf)

At each remaining prime choose a reduction $z$ of $\alpha$. Every relevant base partition agrees with its native partition by the same norm bound. Every $`Q`$th root of $z$ is a square because the $`2Q`$th roots all reduce into the prime field. Its order is at least that of $z$ and divides $(p-1)/2$. This gives attainment of (3) at the prescribed width.

## The first change of minimizer

The minima of $Y_j(\alpha)$ for $1\le j\le10$ are respectively

~~~math
                    2,4,7,12,20,33,54,88,134,196.
~~~

Among the pairs $(Y_8,Y_9)$ only $(88,143)$ and $(90,134)$ are minimal in the coordinatewise order. They occur at the golden ratio and the plastic number respectively, proving (2). Thus when $v/q$ crosses $\log(90/88)/(\log(90/88)+\log(143/134))$ the minimizing pair changes. The following exact PARI/GP check ranges over all algebraic units. Through width ten every degree at least eight either has an injective list at widths below eight or gives at least $2^8$ sums, which already exceed the candidate minima there. The argument for (3) handles all remaining degrees. [Earlier short-width minima](the-sharp-check-length-for-all-exponent-gcds-at-least-one-seventh-of-the-width.md) · [The golden and plastic counts at sparse collisions](../2026-12-11/when-one-sparse-collision-at-an-integer-power-forces-original-binary-growth.md)

There is also a sharp result on the positions themselves. For $a=8q+v$, the larger maximum number of dissociated positions at any two distinct roots is **at least $4q$**, and $4q$ is the exact worst case for every $0\le v<q$. Here dissociated means that all subset sums on the retained positions are distinct. The construction uses only two candidate patterns. At a nontorsion base either its positions $0,1,2,3$ or its positions $0,2,4,6$ are dissociated. Otherwise the product $G$ of all noncyclotomic factors of signed four-position differences would have both the base and its square as zeros. The check below gives $\gcd(G(T),G(T^2))=1$. The same conclusion holds at eligible finite bases for sufficiently large $p$ by the signed-word transfer at width seven. Use the successful four positions in each of the $q$ exponent classes at a root with the exact product partition. At the plastic number every five of the first nine positions have a collision, as the finite check below verifies. The splitting argument therefore realizes the upper bound $4q$ as well.

~~~gp
support_count(P,n)={
  my(A=[0],t=Mod(1,P));
  for(j=1,n,
    A=setunion(A,Set(vector(#A,i,lift(t+A[i]))));
    t*=Mod(x,P));
  #A
};
signed_factors(n,cap)={
  my(M=Map());
  for(d=1,n-1,
    for(b=0,3^(d-1)-1,
      forstep(c=-1,1,2,
        my(F=x^d+c+sum(i=1,d-1,(b\3^(i-1)%3-1)*x^i));
        my(v=factor(F)[,1]);
        for(i=1,#v,
          if(poldegree(v[i])<=cap && !poliscyclo(v[i]),mapput(M,v[i],1))))));
  Mat(M)[,1]
};
{
my(C=signed_factors(10,7), B=vector(10,j,2^j), pairs=Map());
for(i=1,#C,
  my(P=C[i], D=poldegree(P));
  for(j=1,10,if(2^D<B[j],B[j]=min(B[j],support_count(P,j))));
  my(y=support_count(P,8), z=support_count(P,9));
  if(!((y>=88 && z>=143) || (y>=90 && z>=134)),error("undominated pair"));
  if([y,z]==[88,143] || [y,z]==[90,134],mapput(pairs,[y,z],1)));
if(B!=[2,4,7,12,20,33,54,88,134,196] || #pairs!=2,error("census"));
if([support_count(x^2-x-1,8),support_count(x^2-x-1,9)]!=[88,143],error("golden"));
if([support_count(x^3-x-1,8),support_count(x^3-x-1,9)]!=[90,134],error("plastic"));
}
{
my(C=signed_factors(4,3),G=prod(i=1,#C,C[i]));
if(gcd(G,subst(G,x,x^2))!=1,error("four-position patterns"));
my(t=Mod(x,x^3-x-1), E=vector(512,k,lift(sum(j=0,8,bittest(k-1,j)*t^j))), tested=0);
for(m=0,511,if(hammingweight(m)==5,
  tested++;
  if(#Set(vector(512,k,E[1+bitand(k-1,m)]))==32,error("five positions",m))));
if(tested!=126,error("mask count"));
}
~~~

At width $a=qu$, (3) is $m_u^q$ with $m_u=\min_\alpha Y_u(\alpha)$. Its logarithmic rate per original position is exactly $\log(m_u)/u$. Each $m_u$ is computable, and the infimum of these rates over all $u$ is the unrestricted optimal support exponent by subadditivity at every source. Their uniform positivity as $u$ tends to infinity remains open.

There is also a test for the original problem with no prescribed terminal length. Choose in advance one prime $q=q(a)>(\log(2a))^4$ with $q=o(a)$. It is enough that **at least one** of the $q$ roots of each eligible $z$ have $Y_a(x)\ge e^{ca}$ whenever all $q$ roots exist. One may test only fibers lying in the order interval of (3), with the center of order greater than $\sqrt p$. The same positive exponents $c$ work as in the full uniform subset-sum problem, including the endpoint if positive.

Indeed let $`s_*`$ be the unrestricted infimum of the native limiting rates. Every finite native rate is at least $`s_*`$, by subadditivity at that source. Conversely for any $`c>s_*`$ choose a single unit whose limiting rate is below $c$. As $u=\lfloor a/q\rfloor\to\infty$, its rates at both $u$ and $u+1$ are strictly below $c$ eventually. Formula (3) and its realization put **all** roots below $e^{ca}$ at the same prime, since their common product bound is below it. This also proves $`\log(m_u)/u\to s_*`$. The complete-fiber test is pointwise over primes. For a prescribed growing $q$, the condition $p\equiv1\pmod q$ can select a vanishing proportion of them. [Full prime exponent and its endpoint](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)
