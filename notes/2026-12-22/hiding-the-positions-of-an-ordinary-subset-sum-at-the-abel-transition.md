# Hiding the positions of an ordinary subset sum at the Abel transition

A sharp change in the entropy of **labelled** fair bits determines how much entropy remains when the positions themselves are hidden and the weight of the word is prescribed. The conclusion holds at every prime in the problem. It uses no assumption about the degree or the width of an algebraic lift.

## A fixed number of chosen powers

Let $p$ be an $n$-bit prime, $x$ of order at least $n$, and $`y_i=x^i`$ for $`0\le i<n`$. All entropies are in bits. Draw $j$ independent uniform positions, reveal them, and use independent fair bits as their coefficients. Let $`H_j`$ be the conditional entropy of the resulting sum averaged over the positions. Write $`J_j=H_{j+1}-H_j`$ and use the [finite Abel polynomial](the-abel-gain-of-signed-pairs-and-the-variance-of-the-ordinary-transition.md#two-finite-polynomials-at-the-same-argument)

~~~math
 A_n(z)=1-(1-z)\sum_{j=0}^{n-1} J_j z^j,\qquad
 A_n(s)=1/2,\qquad b=1/\ln(1/s),\qquad W=A_n(s^2)-1/4 .
~~~

Put $a=\ln2$. In a second experiment, add $k$ uniform powers, **all with coefficient one**, without revealing their positions. Write $`U_k`$ for the entropy with sampling without replacement and $`V_k`$ with replacement. We use $0\le k\le n/2$. The other half for $U$ follows by complementation.

Suppose $W$ is sufficiently small and $n$ sufficiently large. For $D=U,V$ and $\sqrt W\le\eta\le1$ we have

~~~math
 \boxed{\displaystyle
   \frac{(a+\eta)b}{2}\le k\le n/2
     \quad\Longrightarrow\quad
   ab-O(bW/\eta)\le D_k\le ab+O\big(bW\ln(2+k/b)\big).}             \tag{1}
~~~

In particular, at $k=\lceil b\rceil$ the two entropies are $b\ln2+O(bW)$. At $k=\lceil ab/2\rceil$ both are $ab+O(b\sqrt W)$. For every fixed $c>a/2$ the error at $k=\lceil cb\rceil$ is $`O_c(bW)`$.

For $1\le k\le\lfloor ab/2\rfloor$ put $l=\lceil ab/2\rceil$. Then

~~~math
 \boxed{\displaystyle
    \log_2\binom{l+k}{k}-O(b\sqrt W)
                  \le D_k\le ab+O(bW).}                             \tag{2}
~~~

In the lower bound one can use any $1\le l\le (a-\eta)b/2$ with error $O(bW/\eta)$ for $k\le l$, $`0<\eta<a`$. A further lower bound for very small weights is given below.

For comparison, [counting the entire binary support](from-the-variance-of-the-transition-to-the-full-count-of-sums.md#the-bound) gave an upper estimate with error $O(bW\ln(2n/b))$ after converting to bits. The new bound for hidden positions at $k\asymp b$ removes this logarithm even if $W\ln(n/b)$ is large. It concerns the probability law of the sum. Exceptional values still matter for the size of the support.

## A convolution inequality for a rare bit

Let $B$ have the Bernoulli law with parameter $t$, where $`0<t\le1/2`$. For a direction $v$ in a finite abelian group and independent noise with law $P$, define

~~~math
          I_t(P)=\mathsf I(B;vB+\text{noise}),\qquad
          R(P)=\sum_y\frac{(P_v(y)-P(y))^2}{2(P_v(y)+P(y))}.
~~~

Here $`P_v(y)=P(y-v)`$ and zero denominators contribute zero. The latter quantity is the mean squared posterior sign for the fair bit, so $`R(P)\le 2(\ln2)I_{1/2}(P)`$ by the [binary comparison](from-the-variance-of-the-transition-to-the-full-count-of-sums.md#every-position-has-a-long-side). For any second independent noise law $Q$ we have, with an absolute constant,

~~~math
        \boxed{\displaystyle
        I_t(P*Q)\le C R(P)\big(t+ I_t(Q)\big).}                      \tag{3}
~~~

Side information specifying the noise laws can be conditioned on first. If the two sets of labels are independent, the product on the right factors after averaging. The term $`I_t(Q)`$ is important. Replacing it by the input entropy would cost a factor of order $\ln(1/t)$ at low densities.

To prove (3) use nats temporarily. For $u\ge0$ let

~~~math
 f(u)=tu\ln u-(1-t+tu)\ln(1-t+tu),\qquad
 f''(u)=\frac{t(1-t)}{u(1-t+tu)}\quad(u>0).
~~~

We have $f(1)=f'(1)=0$ and $`(\ln2)I_t(P)=\sum_y P(y)f(P_v(y)/P(y))`$ by expanding the two relative entropies. Use the continuous perspective limit where $P(y)=0$. For $u\le4$ we have $f(u)\le t(u\ln u-u+1)\ll t(u-1)^2/(1+u)$, by the second derivative bound $f''(u)\le t/u$. For $u>4$ the tangent at four satisfies the same upper estimate since $f(4),f'(4)=O(t)$. The excess above the tangent is the integral of $f''(z)(u-z)$ from four to $u$.

For any law $L$ define $`E_L(z)=\sum_y(L_v(y)-zL(y))_+`$. The tangent calculation and convexity give

~~~math
    \int_4^\infty f''(z) E_L(z)\,dz
        \le (\ln2) I_t(L)
        \le C t R(L)+\int_4^\infty f''(z) E_L(z)\,dz .
~~~

These formulas extend to zero probabilities by limits, or directly by taking the linear slope at infinity. Adding independent noise decreases $R$ by conditional Jensen.

It remains to bound the last integral for $`L=P*Q`$. Split $`P_v`$ as $A+D$ with $`A=\min(P_v,2P)`$ pointwise. The mass of $D$ is $O(R(P))$ by the formula for $R$ on $`P_v>2P`$. Translate $D$ back by $v$ to obtain a subprobability $`D_0\le P`$. For $z\ge4$,

~~~math
 \begin{aligned}
    L_v-zL
     &\le D*Q-(z/2)P*Q
     \\ &\le D_0*(Q_v-(z/2)Q).
 \end{aligned}
~~~

Thus $`E_L(z)\le C R(P)E_Q(z/2)`$. Change variables and use $2f''(2u)\le f''(u)$. The integral from two to infinity for $Q$ is at most $`(\ln2)I_t(Q)`$ by the same tangent argument at two. This proves (3).

## Inserting sites in order of distance

Take any list $`y_i=T^i y_0`$ on $[0,n)$ for an automorphism $T$ of a finite abelian group. At each site independently use the same digit law, a sum of independent Bernoulli variables with parameters $`t_j\le1/2`$. Put $`q=\sum_j t_j`$ and let $`F_m`$ be the entropy of the reading on $m$ consecutive sites. Set $`F_0=0`$. In particular every interval of length $m$ has this entropy, since translation acts by an automorphism.

Take any independent noise $N$ with revealed labels $\mathcal L$, and let $`r_i`$ be its mean fair score $R$ in direction $`y_i`$ given the labels. Put $`\bar r=n^{-1}\sum_i r_i`$. With $Z$ the reading on the $n$ sites,

~~~math
 \boxed{\displaystyle
    \mathsf H(N+Z\mid\mathcal L)-\mathsf H(N\mid\mathcal L)
                \le C\bar r\,(nq+2F_n).}                            \tag{4}
~~~

Indeed, for a fixed order of insertion, let $`d_i`$ denote the increase of entropy on inserting site $i$ **without** $N$. Insert its coins one at a time. In the presence of $N$, (3) bounds the sum of the increases at that site by $`C r_i(q+d_i)`$, since the information terms without $N$ telescope.

Choose a uniform starting site $j$ and insert sites in increasing order of distance from $j$, breaking ties arbitrarily. On inserting $i$, the $`|i-j|`$ sites between the starting point and $i$, including $j$ when distinct, have already been inserted. Dropping all other previous sites only increases the information carried by this digit. Thus

~~~math
        d_i\le F_{|i-j|+1}-F_{|i-j|},\qquad
        \mathbb E_j d_i\le 2F_n/n .
~~~

There are at most two starting points at each distance. This proves (4) even if the largest score is much greater than its average. The same proof permits Poisson digits of mean $q$ by taking the binomial limit, since all output laws are on a fixed finite group.

Conditioning on $N$ as well as its labels gives $`\mathsf H(N+Z\mid\mathcal L)\ge F_n`$. Apply (4) with ordinary noise from $m$ independent draws with their positions known. Then

~~~math
         F_n\le H_m+C J_m(nq+2F_n),                                  \tag{5}
~~~

since $`\bar r\le2(\ln2)J_m`$. This is the step where the information from the second noise in (3) is paid for by the very quantity being estimated.

## The upper estimate

Return to the prime problem. The [tail estimates (3), (4), (6)](from-the-variance-of-the-transition-to-the-full-count-of-sums.md#every-position-has-a-long-side) give

~~~math
   W\gg b/n\gg(\ln\ln n/\ln n)^3,\qquad
   J_m\ll bW/m,\qquad H_m\le ab+C bW(1+\ln(m/b))
                        \quad(m\ge\lceil16b\rceil).
~~~

Take $m=\lceil16b+nq\rceil$ in (5). The term in $`F_n`$ on the right has coefficient $O(bW/m)$ and can be absorbed for sufficiently small $W$. As $`H_m\le m`$, this gives

~~~math
            F_n\le ab+C bW\ln(2+nq/b).                              \tag{6}
~~~

Take Bernoulli or Poisson digits of mean $q=k/n$. Given the total digit count $T$, the entropy of the sum is respectively $`U_T`$ or $`V_T`$. For $U$ this means a uniform subset. For $V$ it follows from the multinomial law of independent Poisson counts conditioned on their sum. In either case $`|D_{j+1}-D_j|\le\log_2 n`$ by appending one random position and keeping that position to reverse the operation. Thus $`D_k\le F_n+\sqrt k\log_2 n`$ by conditioning and $`\mathop{\mathrm{Var}}T\le k`$. Here $`\sqrt n\log_2 n=o(bW)`$, proving both upper bounds.

In fact if $`Z_k`$ is an independent hidden sum of either kind and $`N_m`$ the labelled ordinary sum with $m=\lceil16b+k\rceil$, then

~~~math
       \mathsf I(Z_k;N_m+Z_k\mid\mathcal L)\ll bW .                   \tag{7}
~~~

Use (4), (5), $`H_m\le m`$ and $`J_m\ll bW/m`$, then condition on $T$ and couple adjacent counts as above with $`N_m`$ present. The bound is uniform through $n/2$.

## Revealing part of a larger subset

The increments $`J_j`$ are nonincreasing by data processing. Thus $`A_n`$ is the generating polynomial of $Y$ with $`\Pr(Y>j)=J_j`$ for $`0\le j<n`$, and $`H_m=\mathbb E\min(m,Y)`$ for $m\le n$. Since $\mathbb E e^{-Y/b}=1/2$ and $`\mathop{\mathrm{Var}}(e^{-Y/b})=W`$, the mean value theorem gives

~~~math
       \Pr(Y\le bt)\ll \min\{1,W/(a-t)^2\}\qquad(0\le t\lt a).
~~~

The same estimate holds for $\Pr(Y>bt)$ when $`a<t\le17`$. Integrating on the appropriate side of $a$, using $`H_{\lceil16b\rceil}=ab+O(bW)`$ on the upper side, gives for $0\le m\le 4b$

~~~math
      |H_m-\min(m,ab)|\le C bW/(\sqrt W+|m/b-a|).                   \tag{8}
~~~

Use a list of $2l\le4b$ slots with $l\ge1$. For $V$ draw the positions independently. For $U$ draw them uniformly without replacement. In the latter case the fair reading entropy averaged over the list differs from $`H_{2l}`$ by $O(l^2/n)$, by resampling each repeat among unused positions. Changing one weight costs at most one bit by independence of the bits. Given the list, replace the random number of ones by exactly $l$ uniform ones. The mean entropy of this sum is at least

~~~math
                  H_{2l}-O(bW).                                     \tag{9}
~~~

Indeed conditioning on the number of ones costs at most $`\log_2(2l+1)`$ and the mean absolute deviation from $l$ is at most $\sqrt l$. The same coupling of adjacent sizes costs at most $`\log_2(2l)`$ per step. These errors and $l^2/n$ are $O(bW)$.

For $k\ge l$, in the experiment without replacement reserve $k-l$ additional positions uniformly outside the list. With replacement use extra independent positions. The union with the chosen $l$ slots has the required law. Conditioning on the list and extra positions gives $`D_k\ge H_{2l}-O(bW)`$. Take $l=\lceil (a+\eta)b/2\rceil$ to prove the lower bound of (1). Taking $l=\lceil ab/2\rceil$ proves the assertion at the endpoint.

For $k\le l$, disclose $l-k$ uniformly chosen ones of the $l$-subset instead. This disclosure costs at most

~~~math
            \log_2\binom{2l}{l-k}-\log_2\binom{l}{l-k}
              =\log_2\binom{2l}l-\log_2\binom{l+k}{k}
~~~

bits of information about the reading given the list. The first term counts possible disclosures and the second is their entropy given even the entire subset. The undisclosed positions have the required marginal law. Subtract the known contribution and then drop the conditioning. By (9),

~~~math
       D_k\ge \log_2\binom{l+k}{k}-(2l-H_{2l})-O(bW).
~~~

This and (8) prove (2) and its variant.

## A single increment with no labels

There is a way to locate the relevant count using **only** the ordinary random walk. Let $`Z_j`$ be a sum of $j$ independent uniform draws from $`\{1,x,\ldots,x^{n-1}\}`$. The integer

~~~math
                   K=\min\{j\ge1:V_j\le j\}
~~~

exists since $`V_n\le\log_2 p\le n`$. Define $`g=V_{K+1}-V_K`$. It equals the information about one summand in $`Z_{K+1}`$. For small $W$ we have

~~~math
 \boxed{\displaystyle K=ab+O(bW),\qquad 0\le g\ll W.}               \tag{10}
~~~

Indeed the increments $`V_{j+1}-V_j`$ decrease by data processing, so $`V_j/j`$ decreases. At the integers nearest $2ab/3$ and $4ab/3$, (1) gives $`V_j=ab+O(bW)`$, with the first strictly above $j$ and the second below. Apply (1) at $K$ and $K-1$ between these counts, enlarging the range by one for rounding. This gives the estimate for $K$. The secant from the first count to $K$ bounds $g$ above by $O(bW)/\Omega(b)$. In particular (10) applies even when the error term in the full support estimate exceeds its main term.

Consequently uniform exponential growth of the ordinary binary sums is equivalent to the existence of an absolute $c>0$ such that for all sufficiently large eligible inputs,

~~~math
               \boxed{\displaystyle \frac K n + g \ge c.}             \tag{11}
~~~

For sufficiency use (10), $b/n\ll W$ and the [equivalence for the finite Abel variance](the-abel-gain-of-signed-pairs-and-the-variance-of-the-ordinary-transition.md#two-finite-polynomials-at-the-same-argument). In particular (11) would exclude every sequence with $W\to0$.

For necessity, uniform exponential growth gives a set of $r\ge\delta n$ positions with distinct binary sums, for a fixed $\delta>0$, by the [binary shattering bound](../2026-12-19/one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#from-the-independent-set-to-the-full-support). Among $j$ draws keep the positions of this set that occur exactly once. Reveal which slots were kept and all positions in the other slots. Conditional on this information the $L$ kept positions form a uniform subset of the positions of the set not used in the revealed slots, by symmetry. Their sum determines that subset, and

~~~math
   \mathbb E L=j(r/n)(1-1/n)^{j-1},\qquad
   V_j\ge \mathbb E L\cdot\log_2((r-j)/j) \qquad(1\le j\lt r/2).
~~~

Use $\binom{N}{L}\ge(N/L)^L$ for $L>0$. Thus $`V_j>j`$ throughout $`1\le j\le c_\delta n`$ for small enough $`c_\delta>0`$, proving necessity.

For a direct probability formulation, let $`\mu_j`$ be the law of $`Z_j`$ and $`\mathsf D_2`$ denote relative entropy in bits. Then

~~~math
          g=\frac1n\sum_{i=0}^{n-1}
              \mathsf D_2\big(\mu_K(\,\cdot-x^i)\ \Vert\ \mu_{K+1}\big).
~~~

Every term is finite since the second law is the average of the translated laws. The open estimate is a positive lower bound on this average when $K/n$ is small. Replacing $K$ by a fixed proportion of $n$ would remove the location of the first crossing from the question.

## The cost of hiding exactly a few ones

For weights well below the crossing, (2) can lose its entire main term. Uniformly for $1\le k\le b/12$, both sampling conventions satisfy

~~~math
 \boxed{\displaystyle
       D_k\ge k\log_2\frac{1}{k/b+W/\ln(1/W)}-O(k).}                \tag{12}
~~~

In particular when $W\to0$ and $k=o(b)$ the entropy per draw diverges. The estimate does not require $k$ to grow.

Take $m=\lfloor b/3\rfloor$ slots with positions $\mathcal L$ sampled according to the desired convention, independent fair bits $`X_i`$ and sum $Z$. Use nats in this proof. Write $h$ for binary entropy in nats. By (8) and the same repeat comparison as for (9),

~~~math
               \mathsf H(X\mid Z,\mathcal L)\ll mW .
~~~

Write $C$ for the number of ones and condition on $`E=\{m/3\le C\le 2m/3\}`$. This event has probability at least $1/2$ for large $m$. We have $k\le m/3$. Reveal $C$ and all but a uniform $k$-subset of its ones, recording the revealed ones by an indicator vector $B$. The hidden subset is uniform on the $m-C+k$ unmarked slots given $\mathcal L,C,B$. Given just $E$ its powers have the required law since the slot selection is independent of the positions. Subtract the revealed contribution to obtain

~~~math
 (\ln2)D_k\ge
   \mathbb E\left[\ln\binom{m-C+k}{k}\ \middle|\ E\right]
          -\mathsf H(X\mid Z,\mathcal L,C,B,E).                      \tag{13}
~~~

We estimate the last term on the scale of $k$. In the rest of the proof take expectations conditional on $E$. For each $i$ let $`\theta_i`$ be the probability of a one given $Z,\mathcal L,C$ and the earlier bits. Put $`\epsilon_i=\min(\theta_i,1-\theta_i)`$ and $u=k/C$. Then

~~~math
       \sum_i\mathbb E h(\theta_i)\ll mW,\qquad
       \sum_i\mathbb E u\theta_i=k .
~~~

The first assertion follows by the chain rule since including $C$ only lowers mean uncertainty, and conditioning on the event costs at most a factor two in this bound. The second uses that the bit count is $C$.

In the chain rule for the residual entropy, keep only $`B_i`$ of the flags at slot $i$. Given a one, the chance of no flag there is exactly $u$, even given the earlier bits, the count and the sum. Thus the contribution of that slot is at most the expectation of

~~~math
  u\theta_i\Psi\left(\frac{1-\theta_i}{u\theta_i}\right),\qquad
        \Psi(z)=\ln(1+z)+z\ln(1+1/z).
~~~

This is the probability of no flag times the posterior entropy on that event. Use continuous endpoint values. The function $\Psi$ is increasing and concave, with $z\Psi'(z)\le1$. Consequently for $`0<\theta<1`$ and $\epsilon=\min(\theta,1-\theta)$,

~~~math
    u\theta\Psi\left(\frac{1-\theta}{u\theta}\right)
       \le u\theta\Psi(\epsilon/u)+2u h(\theta).
~~~

Indeed the ratio of the two arguments is at most $1/\theta^2$. The last terms sum to $O(kW)$.

Put $\delta=W/\ln(1/W)$. Replace $`\epsilon_i`$ by zero where it exceeds $\sqrt\delta$, obtaining $`\epsilon'_i`$. On the retained part $`h(\theta_i)\ge(\epsilon_i/2)\ln(1/\delta)`$, hence $`\sum_i\mathbb E\epsilon'_i\ll m\delta`$. On the discarded part $`h(\theta_i)\ge(\sqrt\delta/2)\ln(1/\delta)`$, so the mean number of discarded sites is $O(m\sqrt\delta)$. For every site,

~~~math
 \Psi(\epsilon_i/u)\le
 \Psi((\epsilon'_i+\delta)/u)+
           \mathbf1_{\epsilon_i>\sqrt\delta}\ln(1/\delta).
~~~

The extra terms cost $O(k\sqrt\delta\ln(1/\delta))$ after weighting by $`u\theta_i`$. Apply Jensen with weights $`u\theta_i`$ and total mean weight $k$ to bound the residual entropy by

~~~math
             k\Psi(O(m\delta/k))+O(k)
                       \le k\ln(1+O(m\delta/k))+O(k).
~~~

The last step uses $z\ln(1+1/z)\le1$. The binomial term in (13) is at least $k\ln(m/(3k))$. Subtraction proves (12).
