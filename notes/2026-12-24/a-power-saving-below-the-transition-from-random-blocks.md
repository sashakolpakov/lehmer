# A power saving below the transition from random blocks

## One expanding root carrying a positive share

Let $\beta$ be a nontorsion algebraic unit with $H=\ln M(\beta)>0$ sufficiently small. Let $g$ be the largest log modulus of an expanding conjugate. Use the notation

~~~math
             \eta=g/H,\qquad E=1+\ln(1/\eta),\qquad A=\ln(1/g).
~~~

For a finite set $I$ of integer positions put

~~~math
 \begin{aligned}
      F_I(t)&=\mathbb E_\chi\exp\left(t\sum_{j\in I}\Re\chi(\beta^j)\right),
      \\ Z_I(z)&=\sum_{\substack{w\in\{0,\pm1\}^I
                             \\ \sum w_j\beta^j=0}} z^{|\mathrm{supp}\, w|},
      \\ P(t)&=\lim_{n\to\infty} n^{-1}\ln F_{[0,n)}(t),
             \qquad x(\lambda)=P(\lambda H)/H ,
 \end{aligned}
~~~

where $\chi$ is a Haar character of $\mathbb Z[\beta]$. The limit is taken at the given unit.

**Theorem.** For every fixed $`0<\lambda<1`$ and $`\eta_0>0`$ there exists $\delta>0$ such that, if $`\eta\ge\eta_0`$, then

~~~math
     \boxed{\displaystyle
         0\le\ln Z_I(\lambda H/2)\le \ln F_I(\lambda H)
                            \ll_{\lambda,\eta_0} |I| H^{1+\delta}.}    \tag{1}
~~~

The other expanding roots can be arbitrary. The [full pressure estimate](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) gives $x(\lambda)=o(1)$ with no hypothesis on $\eta$. Under tightness of all the expanding log masses, the [primitive estimate (11)](primitive-returns-at-several-expanding-conjugates.md#the-first-correction-to-the-gaussian-moments) gives $`O(|I|H^2)`$ for $`\ln F_I`$. Here only one root must carry a fixed positive share, even a small one.

The main estimate is a differential inequality, valid without any restriction on $\eta$. With an absolute $C$, at differentiability points $`0<\lambda<1`$ we have

~~~math
      \boxed{\displaystyle
      x(\lambda)\le C H+
            C E\left(\frac1A+\frac{x(\lambda)}\eta\right)
                                      \lambda x'(\lambda).}           \tag{2}
~~~

## A word sampled with its exponential weight

It suffices in this proof to treat $g\ge H^2$, so $A\le 2\ln(1/H)$. Indeed if $\eta\le H$ then either $x\le H$ or $x/\eta\ge1$, and in the latter case $x\le\lambda x'$ by convexity and $x(0)=0$.

Write $`F_n=F_{[0,n)}`$ and $t=\lambda H$. Expand the exponential into the sum over signed multiplicity tables $`m=(m_j^+,m_j^-)_{0\le j<n}`$ returning to zero. Their weights, size and probability are

~~~math
        W_t(m)=\frac{(t/2)^k}{\prod_j m_j^+!m_j^-!},
        \qquad k=\sum_j(m_j^++m_j^-),\qquad
        \Pr_t(m)=W_t(m)/F_n(t).
~~~

For any partition of the sites into consecutive blocks of length $B$ and a possible shorter last block, let $`N_B`$ count blocks containing at least one term. For $g\ge H^2$ we prove

~~~math
 \boxed{\displaystyle
         \mathbb E_t N_B
             \ll n H^2+
                    \left(\frac1A+\frac1{gB}\right)
                               (E\,\mathbb E_t k+n g^2).}             \tag{3}
~~~

Decompose each table deterministically into primitive returning multisets. Include all terms, even opposite pairs. Give each primitive piece of length $s$ a nonnegative cost as follows.

* If $s\le A$, charge $s$.
* For $s>A$, evaluate at a root of log modulus $g$ and use the [tree at one conjugate (8)–(10)](the-size-of-a-fiber-seen-from-a-collision.md#a-tree-using-one-conjugate). With $l$ internal vertices and $S$ the sum of all gaps between consecutive child heights, charge $lA/2+S/8$.

Let $`D_{\rm short},D_{\rm long}`$ be the total costs for the short and long pieces respectively. A vertex's immediate leaf children occupy sites within a single interval whose length in units of $g$ is at most the sum of its child gaps. This uses all signs together. Thus

~~~math
               N_B\le D_{\rm short}+\left(4/A+8/(gB)\right)D_{\rm long} .               \tag{4}
~~~

Here is a useful refinement. Choose $u=cg$ with absolute $c>0$ sufficiently small. For each primitive piece $v$ let $D(v)$ be its individual cost. Then

~~~math
      \sum_{v} W_{2u}(v)e^{D(v)}\ll n g^2,\qquad
      \sum_{v:\, |v|> A} W_{2u}(v)e^{D(v)}\ll n g^3,                 \tag{5}
~~~

where $`|v|`$ counts terms with multiplicity. For the short pieces the [rank-one count (3)](balanced-assignments-for-short-equations-and-half-matchings.md#counting-with-arbitrary-coefficients-and-varying-equations) gives at most $n(C s)^{Cs}$ choices for each $s$. Sum $(C s)^{Cs}(e u)^s$ from two to $\lfloor A\rfloor$, using that the ratio of successive bounds is $O(g A^C)=o(1)$. For long pieces, the tree estimate bounds the sum of $e^{S/8}$ for fixed $s,l$, up to translation, by $C^s g^{-(s-1-l)}$. Repetitions cause zero gaps, which are included in the estimates. The extra weight $g^{-l/2}$ for starts and the activity give at most $n(Cc)^s g^{1+l/2}$. Sum first in $l\ge1$, then over $s>A$, taking $`Cc<e^{-3}`$.

Consequently

~~~math
       \sum_m W_{2u}(m)\exp(D_{\rm short}+D_{\rm long})\le \exp(O(n g^2)).
~~~

Indeed sum over all multisets of placed primitive pieces. For a specified decomposition the weight of the table is at most the product of the piece weights divided by the factorials of their repeat counts. This follows by permuting distinguishable occurrences at each signed site among the pieces, then forgetting the order among identical pieces. The selected decomposition for each table contributes at least its required weight.

Use Jensen on $`\exp(D_{\rm short}+D_{\rm long})(2u/t)^k`$ under $`\Pr_t`$, recalling that $`F_n(t)\ge1`$. This yields

~~~math
         \mathbb E_t (D_{\rm short}+D_{\rm long})\ll n g^2+E\,\mathbb E_t k .
~~~

For short pieces use also the original activity. For any placed primitive piece $v$, the expected number of its copies in the decomposition is at most $`W_t(v)`$. In fact the number of choices of its occurrences from $m$ is the product of the signed-site binomial coefficients. Multiplying by $`W_t(m)`$ and removing the chosen occurrences leaves $`W_t(v) W_t(m-v)`$. Summing and normalizing gives the assertion. Consequently

~~~math
         \mathbb E_t D_{\rm short}
             \le n\sum_{2\le s\le A}s(Cs)^{Cs}(H/2)^s
             \ll nH^2 ,
~~~

where $A\le2\ln(1/H)$ matters. These two expectation bounds and (4) imply (3).

## The cost of omitting a random half of the blocks

Independently keep each block with probability $1/2$ and use $J$ for the retained sites. Expanding as above and applying Jensen gives

~~~math
        \ln F_n(t)-(\ln2)\mathbb E_t N_B
              \le\ln\mathbb E_J F_J(t).
~~~

On the other hand $`\ln F_J(t)\le |J|P(t)`$, since [inserting one site](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character) costs at most the limiting full interval increment by nonnegative cosine covariances. Take $B=\lfloor1/P(t)\rfloor$, which is well defined because $`0<P(t)\le H`$ by Fourier positivity with opposite pairs and the trivial upper bound. Since $\ln((1+e^y)/2)\le 3y/4$ for $0\le y\le1$, independence gives

~~~math
                \ln\mathbb E_J F_J(t)\le \tfrac34 nP(t).
~~~

Use (3), divide by $nH$ and let $n\to\infty$ at a differentiability point of $x$. Then $`\mathbb E_t k/(nH)\to\lambda x'(\lambda)`$ by convergence of derivatives of convex functions, or directly by bounding each derivative between its two secants. The contribution of $n g^2/(gB)$ after division is $O(gP(t)/H)=O(H)$, and $1/(gB)\le2x/\eta$. This proves (2).

## Integrating the inequality

For fixed $`0<\lambda<\lambda_*<1`$, if $x(\lambda)>2CH$ then the same inequality holds on $`[\lambda,\lambda_*]`$ by monotonicity. Divide (2) by $x$, and integrate in $d\lambda/\lambda$, using a dummy variable on this interval. The result is

~~~math
     \ln(\lambda_*/\lambda)\le
           2C E\left(\frac1A\ln\frac{x(\lambda_*)}{x(\lambda)}
                         +\frac{x(\lambda_*)-x(\lambda)}{\eta}\right). \tag{6}
~~~

For $`\eta\ge\eta_0`$, the [unconditional pressure limit](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) gives $`E x(\lambda_*)/\eta=o(1)`$. Thus $`x(\lambda)\ll H+\exp(-c_{\lambda,\lambda_*} A/E)`$, proving (1) on choosing $`\lambda_*=(1+\lambda)/2`$. The signed bound follows from $1+t\cos y\le e^{t\cos y}$ and nonnegativity of the factors.

More generally the bound $`x(\lambda)\ll H+\exp(-c_{\lambda,\lambda_*} A/E)`$ holds whenever $`E x(\lambda_*)/\eta=o(1)`$. In particular suppose $E\to\infty$, $E=o(\sqrt{\ln(1/H)})$. At the scale $R=E$, the [intermediate coefficient estimate (7)–(8)](deleting-exceptional-coefficients-before-the-contour-shift.md#restoring-the-intermediate-coefficients-in-decreasing-order) implies this condition if an admissible projection satisfies $`H\sum_{j\ge1}v_j^4=o(E^{-3})`$. Indeed $`x(\lambda_*)\ll H+e^{-4E}`$. We then obtain

~~~math
                P(\lambda H)\ll H\exp(-c_\lambda L/E),
                    \qquad L=\ln(1/H).
~~~

The exponent $L/E$ here grows faster than $E$.

## Consequence for sums in a prime cycle

Suppose $`\eta\ge\eta_0`$. Fix $p>2$, $q=p/(p-1)$ and $`0<\epsilon<1`$. There is $\delta>0$ depending only on $`\epsilon,\eta_0`$ with the following property. For $n$ positions and any $1\le r\le n$ let $`b_i`$ denote the sizes of the classes of equal-sum $r$-subsets. Then

~~~math
           \left(\sum_i b_i^p\right)^{1/p}
                 \le \left(\frac q{(1-\epsilon)H}\right)^r
                                  \exp(O_{\epsilon,\eta_0}(n H^{1+\delta})).
                                                                         \tag{7}
~~~

Use [the Fourier inequality (6)](the-largest-classes-at-every-exponential-rank.md#randomly-keeping-entire-blocks) on the full interval, with $\lambda=1-\epsilon$ and (1). The same estimate applies after any reduction preserving equality of binary sums, in particular on the [long prime reductions](where-the-gaussian-moments-must-break-down.md#the-two-parts-of-the-list).

For example, take $r=\lfloor nH^{1+1/\sqrt L}\rfloor$ with $D\ln(20n)=o(r)$ for the degree $D$. For each $c\in[0,2]$ and $\ln i/r\to c$, (7) gives

~~~math
                  \frac{\ln b_i}r=L+f(c)+o(1)                         \tag{8}
~~~

with the [same function (1)](the-largest-classes-at-every-exponential-rank.md#a-bound-with-no-restriction-on-the-roots). Indeed $nH^{1+\delta}=o(r)$ for each fixed $\delta>0$. Send $\epsilon\downarrow0$ and optimize over $p$ for the upper bound. For the lower bound the [short interval argument](the-largest-classes-at-every-exponential-rank.md#many-distinct-large-classes-in-a-short-interval) only requires $r=o(nH)$ and the stated degree condition in this range of $c$. This proves a rank formula at a prescribed sparse size even when the remaining log masses are diffuse. A uniform positive lower bound on $H$ is still open.
