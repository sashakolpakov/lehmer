# The first integer ratio after one collision at a stride

## A finite test with a short binary word

At an $n$-bit prime $p$ let $x$ have multiplicative order at least $n$. Put

~~~math
 \begin{aligned}
    A&=\sum_{i=0}^{n-1}\{0,x^i\},\qquad
           S=\ln|A|,\qquad k=\log_2(|A+A|/|A|),
    \\ B_m&=\sum_{i=0}^{m-1}\{0,x^{2i}\},\qquad
           D_m=B_m-B_m,\qquad U_m=\{u/v:u,v\in D_m,\ v\ne0\}.
 \end{aligned}
~~~

Write $`m_*`$ for the first positive integer $m$ with $`n\in U_m`$, using $+\infty$ if none exists. Equivalently two distinct ordered pairs in $`B_m^2`$ give the same sum under $(a,b)\mapsto a+nb$.

Fix **any** integer function $w=w(n)\to\infty$ with $w\le\lceil(\ln n)^2\rceil$. Select inputs satisfying

~~~math
                S\le10^{-7} n,\qquad \sqrt n/2\le k\le2\sqrt n         \tag{1}
~~~

and the following extra condition. For at least one integer $1\le t\le 2\cdot10^6 n/w$, require

~~~math
              \boxed{\displaystyle
                 \left|\sum_{i=0}^{w-1}\{0,x^{2ti}\}\right|<2^w.}      \tag{2}
~~~

Thus one ordinary binary collision at a stride suffices for selection. One can restrict to $\sqrt n/\ln n\le t\le\sqrt n$ throughout the finite test below.

**Question.** Does some absolute $C$ give $`m_*\le C\sqrt n\ln n`$ at **every** selected input for arbitrarily large $n$?

For each such $w$, this is equivalent to uniform exponential growth of $`|A|`$ at all eligible primes and multipliers. The [earlier ratio test](from-a-ratio-of-differences-to-an-entire-digit-alphabet-at-the-square.md#a-finite-implication) used the premise $`x\in U_n`$. Here it is unnecessary. The unconditional estimate on this family is

~~~math
          m_*\ll \sqrt n\ln n\left(\frac{\ln w}{\ln\ln w}\right)^3.   \tag{3}
~~~

In particular the loss over the proposed length can grow arbitrarily slowly by the choice of $w$. This does not give a bounded loss, since selection depends on $w$.

## The leading constant

Use the [degree estimate (3)](a-finite-list-from-small-doubling-on-a-fraction-of-the-subset-sums.md#a-degree-bound-for-a-small-part-of-one-row) with the full set $A$ in (1). For all sufficiently large $n$ there is a nontorsion algebraic unit $\theta$ reducing to $x$ with degree $d$ and log Mahler measure $H$ such that

~~~math
         d\le(1+o(1))k,\qquad
         nH\le S\le nH+d\ln(8n),\qquad 0\lt H\le10^{-7}.                \tag{4}
~~~

**Theorem.** With (1)–(2), uniformly as $n\to\infty$,

~~~math
             \boxed{\displaystyle
                  \frac{2m_*H}{d}=\ln n+O(\ln\ln n).}                \tag{5}
~~~

The same estimate holds if the ratio is replaced by a proper affine grid. More precisely, put $d'=[\mathbb Q(\theta^2):\mathbb Q]$. Let $`m_{\rm grid}`$ be the first $m$ for which some $`z,c\in\mathbb F_p`$ with $c\ne0$ satisfy

~~~math
      z+c\sum_{i=0}^{d'-1}[-n,n]_{\mathbb Z}\,x^{2i}\subseteq B_m,
             \qquad \text{all }(2n+1)^{d'}\text{ readings distinct}.   \tag{6}
~~~

Then $`m_*\le m_{\rm grid}`$ and $`2m_{\rm grid}H/d=\ln n+O(\ln\ln n)`$. The first inequality uses just the three constant digits $0,1,n$. The proof works for any unit satisfying (4) at the given reduction.

## A power of small degree with the same measure

Set $\alpha=\theta^2$ and write $`H_\alpha=\ln M(\alpha)`$. Counting embeddings with multiplicity gives

~~~math
                  H_\alpha/d'=2H/d,\qquad H_\alpha\le2H ,
~~~

including when the degree drops on squaring. The collision in (2) lifts to a nonzero ternary polynomial of degree less than $w$ vanishing at $y=\alpha^t$. Indeed, if its value there were nonzero its absolute norm in $\mathbb Q(\theta)$ would be divisible by $p$ and have logarithm at most

~~~math
        2t(w-1)H+d\ln w\le 0.4n+o(n)<\ln p .
~~~

The proof thus allows any stride with $`2t(w-1)H+d\ln w<\ln p`$. We obtain $`a=[\mathbb Q(y):\mathbb Q]<w`$.

The degree drop from $\alpha$ to $y$ need not be $t$. We separate the part giving independent powers, using the [argument with roots of unity](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-period-of-the-degree-losses). Let $F=\mathbb Q(y)$, $`E=F(\mu_t)`$ where $`\mu_t`$ is the group of $t$-th roots of unity, and $l=[E(\alpha):E]$. The latter extension is Galois, as it splits $X^t-y$. The homomorphism $\sigma\mapsto\sigma(\alpha)/\alpha$ embeds its group into $`\mu_t`$. Thus $l\mid t$ and the image is $`\mu_l`$. In particular

~~~math
         \beta=\alpha^l\in E,\qquad
         [\mathbb Q(\alpha):\mathbb Q(\beta)]=l .
~~~

Indeed this degree is at least $l$ since $\mathbb Q(\beta)\subseteq E$, and at most $l$ by the equation for $\alpha$. Write $K=\mathbb Q(\beta)$, $b=[K:\mathbb Q]$ and $G=\ln M(\beta)$. It follows that

~~~math
           d'=lb,\qquad G=H_\alpha,\qquad
                        \frac{G}{lb}=\frac{2H}{d}.                   \tag{7}
~~~

We claim

~~~math
                b\ll w\ln^6(2w),\qquad
                H\ge G/2\gg\left(\frac{\ln\ln w}{\ln w}\right)^3 .   \tag{8}
~~~

Since $y=\beta^{t/l}$, the field $K$ lies between $F$ and $E$. The extension $E/F$ is abelian by restriction to the cyclotomic field. Hence $K/F$ is Galois, and each automorphism over $F$ gives a distinct root of unity $\sigma(\beta)/\beta$ **inside** $K$. Therefore $`b/a\le u=|\mu(K)|`$.

The [abelian subfield bound (1)](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) applies to $\beta$ since it is a nontorsion unit and $G\le 2\cdot 10^{-7}$. The $u$ roots of unity form a cyclic group, so their field has degree $\varphi(u)$. In particular

~~~math
        \varphi(u)\le [K\cap\mathbb Q^{\rm ab}:\mathbb Q]
                                  \ll\ln^3(2b).
~~~

Here $\mathbb Q^{\rm ab}$ is the union of the finite abelian extensions of $\mathbb Q$. Also $u\le2\varphi(u)^2$ since the prime-power factors of $\varphi(u)^2/u$ are at least one except for a possible factor $1/2$ at two. Consequently $b\ll w\ln^6(2b)$. Taking logs gives $\ln(2b)\ll\ln(2w)$, proving the first estimate in (8). Apply the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) at degree $b$, using finiteness for bounded $b$, to obtain the second.

## The first pair collision

For $m\le n$ all binary equalities on the square and all comparisons of their weighted pairs with coefficients $1,n$ lift without loss. The log norm bound in $\mathbb Q(\theta)$ for a nonzero difference is at most

~~~math
             2(m-1)H+d\ln((n+1)m)<\ln p.
~~~

Write $`C_j=\sum_{i=0}^{j-1}\{0,\beta^i\}`$ in characteristic zero and let $`C_0=\{0\}`$. Regrouping by positions modulo $l$ gives the lifted square readings as

~~~math
              \sum_{r=0}^{l-1} \alpha^r C_{j_r},\qquad
           j_r=\#\{0\le i\lt m:i\equiv r\bmod l\}.
~~~

By (7) the first $l$ powers of $\alpha$ are independent over $K$. Thus the readings and the weighted sums of pairs are both Cartesian products in these coordinates. A collision of distinct pairs exists if and only if there is one in the longest row $`C_{\lceil m/l\rceil}`$. In one direction take any coordinate where the pairs differ and pad with zeros. In the other direction hold every other row fixed.

Let $`j_*`$ be the first positive $j$ with a collision of distinct pairs on $`C_j`$ under the sum with coefficients $1,n$. The following bounds give the transition,

~~~math
 \begin{aligned}
      jG>b\ln(1+2(n+1)j)&\quad\Longrightarrow\quad j_*\le j,
      \\ j_*\le j&\quad\Longrightarrow\quad
                  (j-1)G\ge b\ln(n/j).
 \end{aligned}                                                        \tag{9}
~~~

For the first inequality the [binary lower bound (8)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) gives $`|C_j|\ge e^{jG}`$. At an embedding $\sigma$ all pair outputs have magnitude at most

~~~math
                (n+1)j\max(1,|\sigma\beta|^j).
~~~

Scaling the coordinates to equal radii by factors with product one, counting complex radii twice, gives radius $(n+1)j e^{jG/b}$. Distinct outputs are at sup distance at least one by the norm of the difference. Packing products of intervals and disks of radius $1/2$ bounds their count by $e^{jG}(1+2(n+1)j)^b$. The first hypothesis in (9) makes this less than $`|C_j|^2`$. Conversely a collision gives $u=nv$ for nonzero $`u,v\in C_j-C_j`$. The absolute norm of $u$ is at most $j^b e^{(j-1)G}$ and at least $n^b$, proving the second implication.

By (8) both $b$ and $1/G$ are bounded by fixed powers of $\ln n$. For a sufficiently large absolute constant $`C_0'`$ take

~~~math
                 j=\left\lceil\frac bG
                     \left(\ln n+C_0'\ln\ln n\right)\right\rceil .     \tag{10}
~~~

Here $\ln j=O(\ln\ln n)$ with an absolute implied constant for each fixed $`C_0'`$ and sufficiently large $n$, since $`C_0'\ln\ln n\le\ln n`$ eventually. Thus the first condition of (9) holds. Also $lj\ll d\ln n/H=o(n)$ by (4), (7) and (8). We can therefore use the product description up to this width. The second implication in (9) now gives

~~~math
            m_*=l(j_*-1)+1,\qquad
                \frac{(j_*-1)G}{b}=\ln n+O(\ln\ln n).
~~~

This proves (5) by (7), and (3) follows by (4) and (8).

## The grid at the same leading length

Use $j$ from (10), increasing $`C_0'`$ by an absolute constant if necessary. Apply [the exact embedding theorem (2)–(3)](exact-affine-embeddings-into-every-stride-with-fixed-extra-length.md#independent-targets-at-several-powers) to $\beta$ with one coordinate, stride one, input length $b$, extra length $j-b$ and alphabet radius $n$. It has no condition on conjugate quotients for this choice. The required inequality holds since

~~~math
                (j-b)G\ge b\ln n+C b\ln(2b(j-b))
~~~

for the absolute $C$ of that theorem, by $\ln(bj)=O(\ln\ln n)$. Thus for some $`z_0,c_0\in\mathbb Z[\beta]`$, $`c_0\ne0`$,

~~~math
            z_0+c_0\sum_{i=0}^{b-1}[-n,n]_{\mathbb Z}\,\beta^i
                          \subseteq C_j .
~~~

Use this same inclusion independently in each of the $l$ rows at width $lj$. The scale is $`c_0`$ in every row and the translations sum with coefficients $\alpha^r$. This gives (6) in characteristic zero since $lb=d'$. The outputs are distinct by independence of the power basis and $`c_0\ne0`$. They are binary readings at width $lj\le n$, so all remain distinct on reduction. In particular the scale stays nonzero. This proves the grid assertion.

## Why the selected inputs still test uniform growth

Suppose $`|A|\ge e^{cn}`$ for some fixed $c>0$ at all sufficiently large bit lengths and all eligible inputs. By (4) we have $H\ge c-o(1)$ on the selected inputs. Equation (5) gives $`m_*\ll_c\sqrt n\ln n`$ there.

Conversely, suppose uniform growth fails. For every fixed choice of the function $w$ at the start, there are selected inputs at **every sufficiently large bit length** with

~~~math
                H\longrightarrow0,\qquad
            d\sim k\sim\sqrt n,\qquad
                \sqrt n/\ln n\le t\le\sqrt n .                        \tag{11}
~~~

Here are the details of imposing (2) on the [construction at every size](a-single-missing-value-for-any-primitive-list-of-weights.md#why-one-deficit-suffices). Failure gives nontorsion units of arbitrarily small positive log measure. Start with one fixed such unit $\gamma$ of degree $`a_0`$ and log measure $`H_\gamma<10^{-8}`$. We can require that no two distinct conjugates have torsion quotient by [grouping the conjugates](exact-affine-embeddings-into-every-stride-with-fixed-extra-length.md#returning-to-the-finite-question).

Take an odd integer $t$ from the [root construction](a-single-intersection-and-the-exact-delay-in-a-prime-cycle.md#realizing-large-delays-at-every-size) with

~~~math
          \theta^t=\gamma,\qquad
          d=a_0 t=\lfloor\sqrt n\rfloor-O_\gamma(1),\qquad
          H=H_\gamma .
~~~

Indeed the required congruence $t\equiv1\bmod B!$ can use $B\ge2$. For this fixed $\gamma$ the stated range of $t$ holds eventually. The [degree-one prime argument](one-prescribed-width-for-the-tauberian-rank-test.md#realizing-a-competitor-at-many-primes) as used in the construction supplies an $n$-bit prime and a reduction $x$ of order at least $n$ for every sufficiently large $n$. The norm estimate preserves binary and doubled readings, and packing gives $`S\le nH_\gamma+d\ln(1+2n)`$.

At stride $2t$ the lifted readings are those at $\gamma^2$, whose log measure is at most $`2H_\gamma`$ and degree at most $`a_0`$. By the same norm packing,

~~~math
            \left|\sum_{i=0}^{w-1}\{0,\gamma^{2i}\}\right|
               \le e^{2wH_\gamma}(1+2w)^{a_0}<2^w
~~~

eventually for this fixed $\gamma$, since $w\to\infty$. A collision remains a collision modulo the prime.

Now take a sequence of such $\gamma$ with $`H_\gamma\to0`$. Use the $i$-th unit starting at a sufficiently large bit length that all the preceding conclusions, the upper bound on $S$ in (1), and $`|d/\sqrt n-1|\le1/i`$ hold thereafter for that unit. Take the starting lengths strictly increasing. Along the resulting inputs [binary doubling at every decay rate](rounding-from-both-ends-and-binary-doubling-at-every-decay-rate.md#the-estimate) gives $k\sim d$, since $n\sim d^2$ and $H\to0$. This proves (11) using these lifts. They even have $\mathbb Q(\theta)=\mathbb Q(\theta^2)$, as opposite conjugates would give opposite conjugates of $\gamma$ by oddness of $t$. Thus one may additionally impose $`x\in U_n`$ by [the field criterion (6)](from-a-ratio-of-differences-to-an-entire-digit-alphabet-at-the-square.md#what-the-first-ratio-detects).

By (5) the ratio $`m_*/(\sqrt n\ln n)`$ tends to infinity on (11). This proves the claimed equivalence also with the narrower stride interval, for every prescribed $w$ tending to infinity in the stated range. A positive lower bound for $H$ independent of $w$ on these selected inputs remains open.
