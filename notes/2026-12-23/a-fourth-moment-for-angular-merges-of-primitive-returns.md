# A fourth moment for angular merges of primitive returns

## An exponential bound with a weight on each split

Let $\beta$ be a nontorsion algebraic unit of degree $d$ with no root-of-unity quotient between distinct conjugates. Write $K=\mathbb Q(\beta)$, $H=\ln M(\beta)$ and $h=H/d$. All averages below use the $d$ complex embeddings of $K$. Put

~~~math
    \omega_\sigma=\left(1+\frac{|\ln|\sigma(\beta)||}{h}\right)^{-1},
        \qquad \bar\omega=\mathbb E_\sigma\omega_\sigma\ge\frac13 .
~~~

The inequality follows by Jensen since $`\mathbb E_\sigma|\ln|\sigma(\beta)||=2h`$. For $z\ne0$ write $`\mathop{\mathrm{ph}}(z)=z/|z|`$. For two nonzero elements $A,B$ of $K$ put

~~~math
  R(A,B)=\frac{|\mathbb E_\sigma\omega_\sigma
                        \mathop{\mathrm{ph}}(\sigma(B/A))|}{\bar\omega},
       \qquad L(A,B)=\mathbb E_\sigma |\ln|\sigma(B/A)||,
       \qquad w(A,B)=\frac{R(A,B)^4}{(1+L(A,B))^2}.
~~~

All three quantities are symmetric, unchanged by common scaling, and $0\le w\le1$. Opposite elements have weight one.

A primitive signed return is a finite set of terms $`\epsilon_j\beta^j`$ with distinct integer exponents and signs $`\epsilon_j=\pm1`$, summing to zero with no proper nonempty zero subsum. Anchor one term at $+1$. For each rooted plane full binary tree whose leaves are the terms, with the anchor first in left-to-right order, assign to every internal vertex the weight $w(A,B)$ of the two sums of terms below its children. Both sums are nonzero. Multiply over the internal vertices and let $\mathcal W(P)$ be the sum of these products over all the trees of a return $P$, including the choices of leaf order.

**Theorem.** There is an absolute constant $C$ such that for every $k\ge2$,

~~~math
              \boxed{\displaystyle
               \sum_{\substack{P\ {\rm primitive,\ anchored}\\|P|=k}}
                       \mathcal W(P)\ \le C^{k-1}.}                    \tag{1}
~~~

In particular for any fixed $\gamma>0$ at most $(C/\gamma)^{k-1}$ anchored primitive returns have $\mathcal W(P)\ge\gamma^{k-1}$. There is no restriction on the exponents or on the size of $H$. A [sufficient condition on individual splits](#which-returns-this-counts) allows the angle and modulus bounds to deteriorate by any fixed power of the size of the smaller child. The estimate does not prove that every primitive return meets the weight threshold.

## Conjugate products and reflection

The key estimate is that for any complex numbers $`|f_\sigma|\le1`$ and any interval $I$ of integers of length at most $1/h$,

~~~math
   \boxed{\displaystyle
        \sum_{n\in I}
           \left|\mathbb E_\sigma\omega_\sigma f_\sigma
                  \mathop{\mathrm{ph}}(\sigma(\beta))^n\right|^4
                        \ll 1 .}                                      \tag{2}
~~~

Here length means the difference of the endpoints. Absorb the left endpoint into the $`f_\sigma`$ to assume $0\le n\le 1/h$. The claim is immediate for $h>1/2$, so take $`0<h\le1/2`$.

Write $`z_i=\sigma_i(\beta)`$, $1\le i\le d$, and take all $D=d^2$ ordered products $`z_i z_j`$ with their multiplicities. Let $`m_z`$ denote the multiplicity of a distinct value $z$, and set $`E=\sum_z m_z^2`$. We use

~~~math
                \frac{E}{D^2}\ln\frac2h\ll h.                          \tag{3}
~~~

Indeed the $d$ conjugates give distinct classes in the free abelian group they generate modulo torsion. These classes form a transitive integral orbit, and every equal product remains equal in the quotient. The [energy bound (3) for such an orbit](../2026-12-18/the-products-of-conjugates-and-a-square-root-rank-bound-for-every-mask.md#additive-energy-of-a-transitive-integral-orbit) gives $E\ll d^3\exp(-c\sqrt{\ln d})$. By the [height bound (4)](../2026-12-18/the-products-of-conjugates-and-a-square-root-rank-bound-for-every-mask.md#product-heights), $H\gg(\ln(2d))^{-3}$. Thus $\ln(2/h)\ll\ln(2d)$ and (3) follows.

Reflect the products into the disk as in the [single-power angular estimate](one-prime-power-to-remove-short-relations.md#an-angular-estimate-uniform-in-the-power). Put

~~~math
       v_z=e^{-|\ln|z||}\mathop{\mathrm{ph}}(z),\qquad
       s_l=D^{-1}\sum_z m_z v_z^l,\qquad \rho=e^{-h}.
~~~

The product of $`(z-z')^{m_z m_{z'}}`$ over ordered distinct values is a nonzero rational integer. Indeed the factors are algebraic integers and their list with multiplicities is Galois invariant. Its log magnitude is nonnegative. Also

~~~math
        |z-z'|\le
            \max(1,|z|)\max(1,|z'|)
                \rho^{-1/2}|1-\rho v_z\overline{v_{z'}}| .
~~~

This follows from reflection and $`|1-v|\le\rho^{-1/2}|1-\rho v|`$ for $`|v|\le1`$. The mean of $`\ln^+|z|`$ over the product list is at most $2h$. Include equal-value pairs in the log sum for the last factor at a cost of at most $E\ln(1/(1-\rho))$. Dividing by $D^2$ and expanding the logarithm gives

~~~math
            \sum_{l\ge1}\frac{\rho^l}{l}|s_l|^2
           \le 4h+\frac h2+\frac{E}{D^2}\ln\frac1{1-\rho}
           \ll h.                                                     \tag{4}
~~~

Since $`\sup_{l\ge1}l\rho^l\le1/h`$, it follows that $`\sum_{l\ge1}\rho^{2l}|s_l|^2\ll1`$.

## The fourth moment for arbitrary phases

On the circle with Haar probability use the Poisson kernel

~~~math
       P_a(\theta)=\frac{\sinh a}{\cosh a-\cos\theta}
                    =\sum_{l\in\mathbb Z}e^{-a|l|}e^{\mathrm i l\theta}
                    \qquad(a>0).
~~~

By (4) and Parseval the positive function

~~~math
     G(\theta)=D^{-1}\sum_z m_z
                P_{h+|\ln|z||}(\theta-\arg z)
~~~

has squared $L^2$ norm bounded by an absolute constant. For any $b\ge h$ the ratio $`P_h/P_b`$ is largest at zero and there equals $\tanh(b/2)/\tanh(h/2)\le b/h$ by concavity. For $`z=z_i z_j`$ we have

~~~math
         \omega_i\omega_j(1+|\ln|z||/h)\le1 .
~~~

Consequently the function

~~~math
      F(\theta)=D^{-1}\sum_{i,j}\omega_i f_i\,\omega_j f_j
                        P_h(\theta-\arg(z_i z_j))
~~~

satisfies $`|F|\le G`$ pointwise. Its Fourier coefficient at $-n$ equals

~~~math
       e^{-h|n|}\left(d^{-1}\sum_i\omega_i f_i
                            \mathop{\mathrm{ph}}(z_i)^n\right)^2 .
~~~

For $`|n|\le1/h`$ the exponential factor is at least $1/\mathrm e$. Parseval now proves (2). The argument permits arbitrary phases depending on the two quantities to be merged, fixed while their relative translation varies.

## Summing over a relative translation

For fixed nonzero $A,B$ in $K$, choose an integer $`n_0`$ minimizing $L(A,\beta^n B)$. A minimum exists because $`L(A,\beta^n B)\ge 2h|n|-L(A,B)`$. By the triangle inequality and minimality,

~~~math
       2h|n-n_0|\le L(A,\beta^n B)+L(A,\beta^{n_0}B)
                    \le2L(A,\beta^n B).
~~~

Apply (2) with $`f_\sigma=\mathop{\mathrm{ph}}(\sigma(B/A))`$. On each of the two intervals where $`j\le h|n-n_0|<j+1`$ the sum of $R(A,\beta^n B)^4$ is bounded absolutely. Sum with weight $(1+j)^{-2}$ to get

~~~math
                  \boxed{\displaystyle
                 \sum_{n\in\mathbb Z} w(A,\beta^n B)\ll 1 .}          \tag{5}
~~~

To prove (1), fix a tree shape and the leaf signs. Normalize each subtree to have first exponent zero. Given the two normalized child configurations, the parent is obtained by translating the right one by an integer $n$. Its new weight is $w(A,\beta^n B)$ for the normalized child sums, and neither child's internal weights change. Keep only configurations with nonzero subtree sums below the root. In summing over $n$ we may drop all requirements on the parent, including disjointness, using (5). Inductively each internal vertex costs one absolute constant. The shape count is the Catalan number at index $k-1$, at most $4^{k-1}$, and there are $2^{k-1}$ ways to choose the remaining signs. Every ordered assignment is recorded by its relative translations. This proves (1).

## Which returns this counts

Fix constants $a\ge0$ and $`0<c\le1`$. Suppose a return admits one of the trees above such that at every split into children with $b$ leaves on the smaller side,

~~~math
        R(A,B)\ge c\,b^{-a},\qquad 1+L(A,B)\le c^{-1} b^a .
~~~

Then $\mathcal W(P)\ge\gamma^{k-1}$ with $\gamma>0$ depending only on $a,c$. Indeed each weight is at least $c^6 b^{-6a}$. Charge $\ln b/b$ to each leaf in the smaller child, choosing one side at ties. The successive sizes charged to any leaf at least double, so its total charge is bounded absolutely. Thus $\sum\ln b\ll k$ over all vertices. The exponential count in (1) applies even when the depths of the trees grow without bound. The same conclusion holds with only an aggregate bound on the sum of $4\ln(1/R)+2\ln(1+L)$ over one tree.

## Consequence for the half matching

At a lift $\beta$ as above, take an arbitrary finite list of powers and a reserved site $i$. Sample the other sites independently at density $q$, or uniformly at a fixed size of fraction $q$. Call a signed change a representation of the reserved power by the sampled powers with coefficients $0,\pm1$. Removing zero subsums yields a primitive return after including the reserved site, translating it to exponent zero and choosing its sign positive. For any fixed $\gamma>0$ and $`Cq<\gamma`$, (1) gives

~~~math
    \Pr\big(\text{some such primitive return }P
                    \text{ has }\mathcal W(P)\ge\gamma^{|P|-1}\big)
       \ \le\ \sum_{k\ge2}(Cq/\gamma)^{k-1}
       \ =\ \frac{Cq}{\gamma-Cq}.                                    \tag{6}
~~~

This uses only that the probability of including $k-1$ specified other sites is at most $q^{k-1}$. The same bound holds at a prime when the signed equalities on the list lift to $\beta$ and reduce back.

In particular, if every [successful half matching](one-random-order-and-a-half-matching-of-ordinary-subsets.md#a-single-prescribed-sample-size) on such lists yielded even one primitive return meeting a fixed positive threshold $\gamma$, (6) at $q\le\gamma/(3C)$ would give the required probability of failure at least $1/2$. It would suffice to prove this for the [long prime reductions of degree records and their powers](one-prime-power-to-remove-short-relations.md#consequences-in-a-prime-cycle). Under failure of uniform growth those inputs have success probability tending to one for every fixed positive sampling fraction, and their signed equalities lift. Hence on those inputs, for every fixed $\gamma>0$ and sufficiently small fixed $q$, success with **all** available primitive returns below this threshold has probability at least $1-Cq/(\gamma-Cq)-o(1)$. Ruling out this event remains open.

## At a sample size just above the logarithm of the count

There is a stronger joint conclusion. Assume failure of uniform exponential growth and use the [prime reductions in (5)](one-prime-power-to-remove-short-relations.md#consequences-in-a-prime-cycle) of units $\beta$ there. Write $p$ for the prime, $`N=\lceil\log_2 p\rceil`$, $x$ for the multiplier and $s$ for the natural logarithm of the binary count divided by $N$. Take the reductions sufficiently long at each step that $N^{-1/5}\ln N\le s$ as well. This is possible since the limiting rate for each fixed unit is positive and $s$ can be kept asymptotic to its log measure along the sequence. We have $s\to0$ and all signed relations on the list lift to $\beta$.

Take **any** factors $f\to\infty$ with $f\le s^{-1/2}$. Put

~~~math
    b=\lceil Nsf\rceil,\quad u=b/N,\quad t=\lfloor(\ln f)/32\rfloor,
    \quad R=\lfloor f^{1/5}\rfloor,\quad h_0=\lfloor b/t^2\rfloor .
~~~

Draw a uniform $b$-set $J$ and an independent uniform binary subspace of dimension $`h_0`$ on it. With probability tending to one there is a single exceptional set $E$ of at most $N/t^2$ sites outside $J$ for which **both** conclusions below hold.

1. For any at most $t$ sites outside $J\cup E$, all signed targets on them and arbitrary prescribed cosets have the [common domain and injections of (1)](every-coset-and-many-targets-with-simultaneous-hasse-readings.md#one-test-with-a-common-domain), including the weight restriction and integer moments. The domain contains at least $(1-1/t)2^b$ words. Require the [stronger prime conditions (5)](every-coset-and-many-targets-with-simultaneous-hasse-readings.md#a-growing-depth-on-the-original-prime) at the $R$ powers and to depth $R$.
2. For **every** primitive signed return on the list with between one and $t$ positions outside $J$, all of these outside positions avoiding $E$, translate any of its outside terms to $+1$ by a shift and a common sign. For the resulting anchored return $P$ at $\beta$,

~~~math
             \boxed{\displaystyle
                  \mathcal W(P)^{1/(|P|-1)}<4Cu .}                    \tag{7}
~~~

In particular this applies to every primitive part through a target term of every change in the first assertion. Such a part exists by decomposing the signed relation successively into minimal zero subsums. As all signed relations on the list lift and reduce, primitivity agrees at the two inputs.

For the first assertion use the [joint support proof of (4)](every-coset-and-many-targets-with-simultaneous-hasse-readings.md#small-joint-support-and-all-targets). Its argument with an arbitrary $b\le N/2$ uses just the sampling probability $b/(2(N-1))$, the dimension $`h_0`$ and the indicated tolerances. Use $N/(2t^2)$ for the exceptional budget at a cost of a factor two in Markov's bound. The log count in bits of the joint readings satisfies

~~~math
                 S/N\ll R^4s+N^{-1/5}\ln N\ll sf^{4/5},
                  \qquad S/b\ll f^{-1/5}.
~~~

Thus $`S\le h_0/2`$ eventually. The first error in that proof is $O(t^4 3^t f^{-1/10})=o(1)$ since $`\ln 3<32/10`$. The remaining two errors tend to zero since $b\ge f\ln 2$ and $`h_0=\lfloor b/t^2\rfloor`$.

For the second assertion fix a possible outside anchor $i$. Declare it bad if any return violating (7) anchored there uses at most $t$ sites outside $J$, including $i$. For a candidate of size $k$, at most $t-1$ of the other $k-1$ sites may be omitted. The probability of this is at most $2^{k-1}u^{k-t}$ by taking the union over subsets of $k-t$ specified sites. There is no candidate with $`k\le r_s`$, where $`r_s\gg(s\ln(1/s))^{-1/3}`$ by the choice of reductions. Summing (1) at threshold $4Cu$ gives

~~~math
      \Pr\{i\text{ bad}\}
           \le \sum_{k>r_s}(4u)^{1-k}2^{k-1}u^{k-t}
           = 2^{1-r_s}u^{1-t}=o(t^{-2}).
~~~

Indeed $`(t-1)\ln(1/u)=O(\ln^2(1/s))=o(r_s)`$. By Markov all bad sites together cost at most $N/(2t^2)$ with probability tending to one. Add them to the earlier exceptional set. This proves both assertions with the order of choices as stated.

For example $f=\ln(1/s)$ forces the threshold in (7) down to $O(s\ln(1/s))$ even as the number of targets grows. A proof that these simultaneous matchings force a single primitive part violating (7) would suffice. The exponential sum of weights in (1) gives an upper bound on the chance of seeing such a part. It leaves the required lower bound open.
