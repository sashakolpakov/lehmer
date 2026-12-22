# Prime and composite degree drops at the first dissociated failure

Fix an integer $L\ge2$. Use either statistic $d_j(x)$ from the [theta series test](a-theta-series-from-square-numbers-of-rows-in-one-prime-cycle.md#finite-coefficients) on $1,x,\ldots,x^{j-1}$. Each is the largest size of an admissible set of positions.

* In the first version admissible means that all binary sums are distinct.
* In the second version every nonempty subset $J$ of the set must fail the test $`\{0,1\}^J+L_3(J)=\mathbb F_3^J`$. Here $L_3(J)$ is the span modulo three of the signed words on $J$ with entries $0,\pm1$ giving zero **before** reduction of the coefficients.

Suppose $m$ is the first positive length at which some nontorsion algebraic unit $\alpha$ satisfies $Ld_m(\alpha)<m$. Take **any** such witness, of degree $d$ and log Mahler measure $H$. Put $A=\mathbb Q(\alpha)$.

## Restrictions on all powers

For a prime $p$ set $f_p=[A:\mathbb Q(\alpha^p)]$. Then

~~~math
            \boxed{\qquad f_p>1\ \Longrightarrow
                   \ 1\lt f_p\lt p-1,\quad f_p\mid p-1 .\qquad}             \tag{1}
~~~

In particular the powers at two and three preserve degree. For the [first drop of the ordinary count](removing-prime-twists-at-the-first-drop.md#prime-indices-of-the-field) the argument excluding $p-1$ used a further minimum. Here we exclude it by replacing one row at a time, without any minimizing assumption on the witness.

For composite powers let $N$ be the least common multiple of the orders of **all** root-of-unity quotients of conjugates of $\alpha$. Include the quotient one. Use

~~~math
           K=\mathbb Q(\alpha^N),\quad E=[A:K],\quad
           \mu_N=\{\xi:\xi^N=1\},\quad T=|\mu_N\cap K|.
~~~

Then $E$ is the maximum degree drop factor over all powers. We have $A=K(\mu_N)$ and $`G=\mathop{\mathrm{Gal}}(A/K)`$ has a cyclic quotient of order $T$. In fact

~~~math
 \boxed{\begin{gathered}
       \prod_{p:\ f_p>1} f_p\ \mid\ E/T,\qquad
       \theta=\eta\alpha^T\in K\quad\text{for some }\eta\in\mu_N,
    \\ \mathbb Q(\theta^s)=K\quad(s\ge1),\qquad
       \deg\theta=d/E,\qquad \ln M(\theta)=TH/E .
 \end{gathered}}                                                     \tag{2}
~~~

The exponent $T$ is the **least** positive exponent for which such an $`N`$th root twist lies in $K$. In particular a noncyclic $G$ forces a saving of at least a factor of two in log measure even when no prime by itself lowers the degree. The [relative norm and Bézout argument](../2026-12-11/the-sharp-number-and-spacing-of-integer-strides-with-small-binary-support.md#all-exceptional-strides-are-small-multiples-of-divisors-of-one-degree) gives the exponent $\gcd(E,N)$, which can be replaced here by its divisor $T$.

## Replacing one row

By the [integer crossing](a-theta-series-from-square-numbers-of-rows-in-one-prime-cycle.md#the-integer-crossing-and-the-return-to-finite-groups),

~~~math
               m=rL+1,\qquad d_{m-1}(\alpha)=d_m(\alpha)=r .
~~~

Group the $m$ positions by their residues $i$ modulo $p$ into rows $R_i$ of lengths $m_i$. Every $m_i<m$. Write $K_p=\mathbb Q(\alpha^p)$. If $f_p=p$, every signed return splits by rows by independence over $K_p$. Hence the statistic is additive across rows in either version, giving $r=\sum_i d_{m_i}(\alpha^p)\ge m/L$, a contradiction.

For $1<f_p<p$ the [relative norm argument](removing-prime-twists-at-the-first-drop.md#prime-indices-of-the-field) gives $\alpha=\zeta b$ where $\zeta$ is a primitive $`p`$th root of unity and $b$ is a nontorsion unit generating $K_p$. Thus $f_p\mid p-1$.

Suppose $f_p=p-1>1$. At $b$ take any admissible set $I$ of size $r$ among the first $m-1$ positions. It exists by minimality of $m$. Fix one row $R_i$. Retain all positions of $I$ outside this row and replace its intersection with the row by an admissible set of size $d_{m_i}(\alpha^p)$ on the full row. We claim that the new set is admissible at $\alpha$.

Indeed, in any signed return at $\alpha$ the row readings at $b$ are identical. This follows because the minimal polynomial of $\zeta$ over $K_p$ is $1+X+\cdots+X^{p-1}$. On the $p-1$ rows outside $R_i$ fix a pattern of row signs with equally many of each sign. Restricting a return to these rows and applying these signs gives a signed return at $b$.

* For dissociation, all the retained coefficients must vanish by admissibility at $b$. Then the replacement row gives only the zero return.
* For the second statistic, suppose a passing subset meets the retained positions. Project onto those positions of the subset and apply the fixed signs. The projected relation space maps into the relation space there at $b$, and the signed binary cube is a translate of the binary cube. Thus those retained positions would pass at $b$, a contradiction. A nonempty subset confined to the replacement row fails by construction.

Consequently $r\ge r-|I\cap R_i|+d_{m_i}(\alpha^p)$ for **each** row. Summing gives $r\ge\sum_i d_{m_i}(\alpha^p)\ge m/L$, again impossible. This proves (1).

## The field of the common power

Two conjugates coincide after taking any given power only if they coincide after taking the $`N`$th power. This proves the maximality of $E$, and $\mathbb Q(\alpha^{Ns})=K$ for every $s\ge1$.

Adjoin $\mu_N$ to $K$. Over this larger field adjoining $\alpha$ gives a Galois extension with group embedded by $\sigma\mapsto\sigma(\alpha)/\alpha$ into $\mu_N$, since all the roots of $X^N-\alpha^N$ are then present. If this group were nontrivial, an element of prime order $p$ would give $p$ distinct conjugates fixing $\alpha^p$, contradicting (1). Thus $A\subseteq K(\mu_N)$. The latter extension of $K$ is abelian, so $A/K$ is Galois and abelian.

For $g\in G$ put $\xi_g=g(\alpha)/\alpha$. These roots of unity generate $\mu_N$. Indeed any pair of conjugates with root-of-unity quotient can be transported by an automorphism of a normal closure so the denominator is $\alpha$. The numerator then has the same $`N`$th power, hence is $g(\alpha)$ for some $g\in G$. The order of the quotient is preserved. This proves $A=K(\mu_N)$.

Take $N>1$, the case $N=1$ being immediate. Write $a_g$ for the exponent giving the action of $g$ on $\mu_N$. Then

~~~math
   T=\gcd\big(N,(a_g-1)_{g\in G}\big),\qquad
   \xi_{gh}=\xi_g\xi_h^{a_g},\qquad
   \xi_h^{a_g-1}=\xi_g^{a_h-1}.                                    \tag{3}
~~~

The last identity uses commutativity. Since $a_g\equiv1\bmod T$, the map $g\mapsto\xi_g\bmod\mu_N^T$ is a homomorphism onto a cyclic group of order $T$, by generation. If $\eta\alpha^s\in K$ with $\eta\in\mu_N$, then $\xi_g^s=\eta^{1-a_g}\in\mu_N^T$ for all $g$, so $T\mid s$.

Conversely write $T\equiv\sum_g c_g(a_g-1)\bmod N$ and take $\eta=\prod_g\xi_g^{-c_g}$. Then (3) gives $h(\eta)/\eta=\xi_h^{-T}$, as required. This gives $\theta$ in (2). Since $\theta^{Ns}=\alpha^{TNs}$ generates $K$, so does $\theta^s$. Comparing positive log radii over all embeddings of $A$ gives $E\ln M(\theta)=TH$.

For $f_p>1$ the group $`G_p=\mathop{\mathrm{Gal}}(A/K_p)`$ has order $f_p$, and $p\mid N$ since it supplies nonidentity ratios in $\mu_p$. The action on $\mu_p$ is nontrivial since $A=K_p(\zeta)$ in the notation of the row proof. Thus $p\nmid T$ and $G_p$ maps to the identity in the quotient of order $T$. The groups $G_p$ generate a subgroup of order $\prod_p f_p$. Indeed (3) shows that $G_p$ fixes $\mu_q$ for each different prime $q$ with $f_q>1$, since the two sides there have coprime orders when $g\in G_p$ and $h\in G_q$. Each $G_p$ acts faithfully on its own $\mu_p$. This proves the divisibility in (2).

## At most one jump in each prime power tower

Fix a prime $p$. Write $H_p$ for the union over $j\ge1$ of the increasing groups $`\mathop{\mathrm{Gal}}(A/\mathbb Q(\alpha^{p^j}))`$. Each group is contained in $G$ since $K\subseteq\mathbb Q(\alpha^s)$ for every $s\ge1$ by the common power argument. Suppose $H_p$ is nontrivial. There are integers $a\ge1$ and $h>1$ such that

~~~math
       [A:\mathbb Q(\alpha^{p^j})]=
             \begin{cases}1,&j\lt a,\\ h,&j\ge a.\end{cases}           \tag{4}
~~~

For odd $p$, $h$ divides $p-1$. For $p=2$ one must have $a\ge2$, $h=2$, with inversion on $\mu_{2^a}$.

To see this take $p^a$ to be the largest order of the $\xi_g$ for $g\in H_p$, all of which have $p$-power order. The action of $H_p$ on $\mu_{p^a}$ is faithful. Otherwise a nonidentity element fixing these roots multiplies $\alpha$ under iteration by all powers of its own ratio. Since that ratio has nontrivial $p$-power order, this would give $f_p=p$.

For odd $p$ the action is already faithful on $\mu_p$. Indeed the kernel of reduction of the units modulo $p^a$ to units modulo $p$ is a $p$-group. Any nontrivial subgroup contains an element of order $p$. If $g$ were such an element with $a_g\equiv1\bmod p$, then

~~~math
                       \xi_g^{1+a_g+\cdots+a_g^{p-1}}=1 .
~~~

The exponent is $p\bmod p^2$ by binomial expansion. Thus $\xi_g$ has order $p$ and $g$ fixes it, again impossible. Now choose $g$ attaining $p^a$. For any nonidentity $u\in H_p$, (3) shows $\xi_u^{a_g-1}=\xi_g^{a_u-1}$ has order $p^a$, so $\xi_u$ also has that order. This gives (4) with $h=|H_p|$ dividing $p-1$.

For $p=2$ we have $a\ge2$ by (1). The same kernel argument using reduction modulo four excludes any involution with $a_g\equiv1\bmod4$, since $1+a_g$ has valuation one. Thus $H_2$ embeds in the units modulo four. Its nonidentity element has ratio of order $2^a$ and acts by inversion since $\xi_g^{1+a_g}=1$. This proves (4) in the remaining case.

The product of **all** the jump factors $|H_p|$ for odd primes divides $E/T$. Indeed each lies in the kernel of the cyclic quotient as $p\nmid T$ by faithful action on $\mu_p$. As in the proof of (2), the different groups fix each other's ratio groups by (3) and act faithfully on their own. This includes jumps first appearing at a proper prime power.

## When the log measure stays unchanged

Suppose $E=T>1$. Then $G$ is cyclic and every prime power $p^b$ exactly dividing $T$ with $p^b>2$ forces a **different** prime $\ell\mid N$ with

~~~math
                        \ell\equiv1\bmod p^b,\qquad \ell\nmid T.      \tag{5}
~~~

Here different means $\ell\ne p$. The same $\ell$ may serve more than one prime power.

To prove this take a generator $g$ of $G$. Its ratio $\xi_g$ has order $N$ since all the ratios are powers of it. Write $a=a_g$. From $g^T=1$,

~~~math
                       N\ \mid\ 1+a+\cdots+a^{T-1}.
~~~

At an odd prime $p\mid T$ the valuation of the right side is exactly $b$, since $a\equiv1\bmod p$. The same holds at two when $4\mid T$. Indeed write $T=p^b u$ with $p\nmid u$. The length-$`u`$ sum is a unit modulo $p$. Each subsequent factor $1+z+\cdots+z^{p-1}$ for $z=a^{up^i}$ equals $p\bmod p^2$ by binomial expansion, using $z\equiv1\bmod4$ for $p=2$. Thus $p^b$ is the entire $p$-part of $N$, and $G$ acts trivially on it.

The order of $a$ modulo $N$ is $T$ by faithfulness. Consequently on some different prime power $\ell^c$ in $N$ its order is divisible by $p^b$. This requires $p^b\mid\ell-1$ and $a\not\equiv1\bmod\ell$, giving (5). For example a nontrivial degree drop with $N$ an odd prime power always gives a strict saving in (2).

## The degree cost when there is a saving

Use $\lambda=\ln2$ for dissociation and $\lambda=(\ln3)/4$ for the second statistic. As $L\to\infty$ through finite first failures we have

~~~math
 \boxed{\displaystyle
    H\le\frac{\ln3+o(1)}{L},\qquad
    \frac md\ge\left(\frac4{3\sqrt[3]{24}}-o(1)\right)
                    \frac{L^{4/3}}{(\ln L)^{1/3}} .}                \tag{6}
~~~

If $E/T\ge2$ for dissociation or $E/T\ge5$ for the second statistic, we obtain

~~~math
 \boxed{\displaystyle
     \ln d\ge (2-o(1))(E\lambda-T\ln3)\frac{m}{dL}.}                 \tag{7}
~~~

In particular $`E\ll\ln d\,(\ln L/L)^{1/3}`$ in these cases. The full degree drop $E$ appears even if the factor saved in log measure is bounded.

Write $S_j(x)$ for the natural logarithm of the number of binary sums. The [Sauer estimate and lower comparison](deleting-positions-until-the-binary-labels-fill-modulo-three.md#the-comparison) give

~~~math
           \lambda d_j(x)\le S_j(x),\qquad
           S_m(\alpha)\le \ln\sum_{i=0}^r\binom mi
                                     \le m\ln(\mathrm e L)/L .
~~~

For the last step use $\sum_{i\le r}\binom mi\le(\mathrm e m/r)^r$ and monotonicity in $r$. The [ordinary inverse argument](removing-prime-twists-at-the-first-drop.md#prime-indices-of-the-field) applied with threshold $2\ln(\mathrm e L)/L$ gives $H\to0$. It uses only the small count at this width. Also $m/L\to\infty$, since a maximal dissociated set represents every power with coefficients $0,\pm1$ and the powers are distinct, so $m\le3^r$. On any subsequence with $LH\ge\ln3$ one has $mH\to\infty$, and the [deletion theorem (1) for binary sums](../2026-12-21/distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#a-bound-at-every-prime) gives $r\ge(1-o(1))mH/\ln3$. This proves the first inequality in (6).

We have $R=m/d>L$ by independence of the first $d$ powers and the existence of a collision. By the [fourth root lower bound (1)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md),

~~~math
    R\ln(\mathrm e L)/L\ge S_m(\alpha)/d
          \ge 24^{-1/4}R^{1/4}(\ln R+\ln\ln R-O(1))^{3/4}.
~~~

First use $\ln R\ge\ln L$ to get $\ln R\ge(4/3-o(1))\ln L$, then substitute back to prove (6).

Finally use the first-length bound at $\theta$ in width $m-1$ and the [power basis volume estimate (4)](the-degree-price-of-a-first-drop-in-ordinary-binary-sums.md#counting-with-the-change-of-basis-retained). By (2),

~~~math
     \lambda\frac{m-1}L\le S_{m-1}(\theta)
       \le (m-1)\frac{TH}E
               +\frac dE\left(\tfrac12\ln d+\ln R+\tfrac12\ln E+O(1)\right).
~~~

Under the stated conditions $E\lambda-T\ln3\gg E$. By (6), $\ln R=o(R/L)$ and $\ln E=O(E)$. Multiplying by $E/d$ and absorbing these errors gives (7).

These restrictions leave open the case of units preserving degree under every power. They also allow a nontrivial cyclic extension with $E=T$ subject to (5), and larger groups at degrees consistent with (6) and (7). No uniform positive lower bound for either statistic follows yet.
