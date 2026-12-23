# How revealing one more position controls the change in a prediction

## A lower bound for retention after independent flips

Let $`a_i`$ be a designated generator among $`a_1,\ldots,a_n`$ in an abelian group. Select a random mask $A$ containing $i$ and, independently, each other position with probability $q$. Use independent fair bits $`B_j`$ on all positions, independent of the mask. Set

~~~math
  X_j=2B_j-1,\qquad Y_A=\sum_{j\in A}B_j a_j,\qquad
  b_A=\mathbb E[X_i\mid A,Y_A].
~~~

For a bounded nonnegative even convex function $G$ on $[-1,1]$ put

~~~math
             f_A=G(b_A),\qquad U(q)=\mathbb E f_A,\qquad
             M(q)=\mathbb E f_A^2 .
~~~

Expectations include the mask. Two choices of $G$ are the indicator of $`\{-1,1\}`$, measuring whether the marked bit is forced by the sum, and the divergence in nats

~~~math
             \phi(b)=\tfrac12((1+b)\ln(1+b)+(1-b)\ln(1-b))
~~~

with $0\ln0=0$. For $G=\phi$, $U(q)$ is the mean information about the bit.

Write $f$ for the full-word function and $`\widehat f(S)=\mathbb E[f\prod_{j\in S}X_j]`$. For $`0<q\le1`$,

~~~math
     \boxed{\displaystyle
     M(1)^2\le M(q)\sum_S q^{|S\setminus\{i\}|}\widehat f(S)^2 .}       \tag{1}
~~~

For the forcing indicator, write $\mu(q)=M(q)=U(q)$. The [signed omission event](when-a-subset-sum-still-forces-a-bit-after-random-flips.md#the-forcing-event) is forcing conditional on $`B_i=0`$. At $\mu(1)>0$, if we start uniformly on that event and flip every other sign independently with probability $(1-q)/2$, then

~~~math
         \boxed{\displaystyle
         \Pr(\text{omission survives})\ge\frac{\mu(1)}{\mu(q)}.}        \tag{2}
~~~

For example, at $q=1-2/k$, a factor of at most ten between the omission probabilities on a thinned word and on the full word would suffice for the retention test. The ratio compares probabilities of two events, with no absolute lower bound required in the comparison.

To prove (1), fix the mask. The posterior $`b_A`$ is also the conditional mean of $`X_i`$ given the full sum and all bits off $A$. Indeed the latter can be subtracted, and the remaining bits were independent of them. Thus the conditional mean of $`b_A`$ given the full sum is the full posterior. Jensen and $f\ge0$ give $`\mathbb E[f f_A]\ge M(1)`$. Since $`f_A`$ uses only the signs in $A$, the projection $`\mathbb E[f\mid A,(X_j)_{j\in A}]`$ can replace $f$ in this product. Its squared norm averaged over $A$ is the sum in (1), since the projection keeps exactly the sets $S\subseteq A$. Apply Cauchy.

For the indicator, the same sum is the joint probability of forcing before and after flipping with the stated probability, since the correlation multiplier of a changed coordinate is $q$ and the marked coordinate stays fixed. Complementation of the entire word gives the same joint probability conditional on either marked bit. Divide by $\mu(1)$ to obtain (2).

## The exact correction for two possible signs

For $j\ne i$ let $`A_j`$ be a mask with $i$ included, $j$ excluded, and all other sites retained independently with probability $q$. Let $S$ be the random set of subset sums of the signed generators $`X_\ell a_\ell`$ for $`\ell\in A_j\setminus\{i\}`$. Define

~~~math
 T(q)=\sum_{j\ne i}\Pr(a_i\notin S,\ a_i+a_j\in S,\ a_i-a_j\in S).
~~~

Let $D(A)$ be the number of individual flips of signs in $`A\setminus\{i\}`$ that take the current signing out of the omission event, set to zero for a signing already outside. Then

~~~math
                    \boxed{\mathbb E D(A)=q(-\mu'(q)-T(q)).}          \tag{3}
~~~

Indeed differentiation of a mask average gives the sum of the changes on including each site, with all other inclusion probabilities fixed. In a section with $`a_i\notin S`$, including $j$ destroys omission for zero, one or both choices of its sign. The corresponding contributions to $-\mu'$ are $0,1/2,1$. The mean outgoing counts on actually including $j$ are $0,1/2,0$, respectively. If $`a_i\in S`$ all contributions vanish. This proves (3), including the endpoint $q=1$.

## A derivative inequality for posterior moments

For a fixed mask, define the energy over signs off the marked site by

~~~math
  \mathcal D_A(f_A)=\frac14\sum_{j\in A\setminus\{i\}}
       \mathbb E_X\big[(f_A(X)-f_A(X^{(j)}))^2\big],
~~~

where $X^{(j)}$ flips sign $j$. With $`A_j`$ as above and $`A_j^+=A_j\cup\{j\}`$, set

~~~math
       R(q)=2\sum_{j\ne i}
             \mathbb E[f_{A_j^+}(f_{A_j}-f_{A_j^+})]\ge0 .
~~~

Each term is nonnegative by conditional Jensen, since $`b_{A_j}`$ is the posterior after disclosing bit $j$ in $`A_j^+`$. For $`0<q\le1`$ put

~~~math
      c(q)= (1-q)\frac{\ln(q/(1-q))}{2q-1},\qquad
                    c(1/2)=1,\qquad c(1)=0 .
~~~

Then

~~~math
 \boxed{\begin{aligned}
      \mathbb E_A\mathcal D_A(f_A)&\le q(-M'(q)-R(q)),
 \\ M(q)\ln\frac{M(q)}{U(q)^2}
        &\le 2\mathbb E_A\mathcal D_A(f_A)+c(q)q(-M'(q)-R(q))
        \\ &\le (2+c(q))q(-M'(q)-R(q)).
 \end{aligned}}                                                       \tag{4}
~~~

Use zero when $M(q)=0$. In particular, at full retention $B=M(1)>0$,

~~~math
          -M'(1)\ge R(1)+\tfrac12 B\ln(B/U(1)^2).
~~~

For the forcing indicator $R(q)=0$ and $`2\mathbb E_A\mathcal D_A=\mathbb E D(A)`$ by counting both ends of each outgoing edge. Thus the middle bound of (4) keeps the correction $-qT(q)$ from (3).

To prove (4), the exact algebraic identity is

~~~math
     -M'(q)-R(q)=
                  \sum_{j\ne i}\mathbb E(f_{A_j}-f_{A_j^+})^2 .
~~~

For each $j$ the deleted value is independent of the sign at $j$ conditional on all other signs and the mask. Squared distance to that value dominates the variance in sign $j$, giving the first bound.

For the rest write $`\mathop{\mathrm{Ent}}(W)=\mathbb E[W\ln(W/\mathbb EW)]`$ on nonnegative variables. Jensen under the density $`f_A^2/M(q)`$, applied to $`\ln(1/f_A)`$ on its support, gives

~~~math
       \mathop{\mathrm{Ent}}(f_A^2)\ge M(q)\ln(M(q)/U(q)^2).
~~~

All these expectations have the same values upon fixing $`X_i=-1`$ by global complementation and evenness of $G$. The other coordinates are independent, each taking values absent, positive, negative with probabilities $1-q,q/2,q/2$. Entropy on this product is bounded by the sum of mean coordinate entropies. This tensorization follows by splitting entropy into the mean conditional entropy and entropy of the conditional mean, then using convexity of entropy as a functional of $W$ by the log-sum inequality and inducting.

At site $j$ let $`u_0,u_+,u_-`$ be the three values of $`f_A`$ in that section and $`v^2=(u_+^2+u_-^2)/2`$. Split the entropy of the squared values between the sign and the inclusion indicator. The two-point bound below gives at most

~~~math
       \frac q2 (u_+-u_-)^2+q c(q)(u_0-v)^2 .
~~~

The squared distance in the second term is at most the average of $`(u_0-u_+)^2,(u_0-u_-)^2`$ by the reverse triangle inequality. Summing proves (4).

For completeness, the two-point entropy of squared values $a^2,b^2$ with respective probabilities $1-q,q$ is at most $q c(q)(a-b)^2$ for $a,b\ge0$. For $q\ne1/2$ in $(0,1)$ scale to $a=1$, $b=t$ and let $F(t)$ be the proposed upper bound minus the entropy. The function and its first derivative vanish at both $1$ and $(1-q)/q$. We have $F''(1)=2q(c(q)-2(1-q))>0$ by $`\mathop{\mathrm{arctanh}}(s)/s>1`$ at $s=2q-1$. Also

~~~math
        F'''(t)=\frac{4q(1-q)(qt^2-(1-q))}{t(1-q+qt^2)^2}.
~~~

Thus $F'''$ has only one positive zero. By Rolle's theorem with multiplicities, $F$ has no further positive zeros and the two stated zeros are exactly double. Its sign is positive away from them. Use continuity for all omitted cases.

## The conditional information between pairs of bits

At $G=\phi$ we have the independent bound

~~~math
 \begin{aligned}
       -U'(q)&=\sum_{j\ne i}\mathbb E_{A_j}
                   \mathsf I(B_i;B_j\mid Y_{A_j^+},A_j^+),
       \\ -M'(q)-R(q)&\le 2(-U'(q)).
 \end{aligned} \tag{5}
~~~

In the first line the information is evaluated at the given mask. This identity is the entropy chain rule for revealing the extra sign. To prove the inequality, let $`P_a`$ be the law on $`\{-1,1\}`$ with mean $a$. For $a=\sin s,b=\sin t$ with both angles in $[-\pi/2,\pi/2]$, Jensen on the square root likelihood ratio gives

~~~math
 D_{\mathrm{KL}}(P_a\Vert P_b)\ge -2\ln\cos((s-t)/2)
                                  \ge (s-t)^2/4.
~~~

Indeed the sum of the square roots of matching atom products is $\cos((s-t)/2)$. The absolute derivative of $\phi(\sin s)$ is $`|w|/\cosh w`$ at $`w=\mathop{\mathrm{arctanh}}(\sin s)`$, at most $1/\sqrt2$ since $\cosh w\ge1+w^2/2$. Hence $`|\phi(a)-\phi(b)|^2\le2D_{\mathrm{KL}}(P_a\Vert P_b)`$. Apply this to the posterior after and before revealing $j$. The mean relative entropy is the information in (5), proving the claim. In particular

~~~math
   \sum_{j\ne i}\mathsf I(B_i;B_j\mid Y_{\mathrm{full}})
                      \ \ge\ \frac B4\ln\frac B{U(1)^2} .             \tag{6}
~~~

This is a lower bound for the effect of disclosing other positions when an individual prediction has a large fourth moment compared with its squared second moment.

## An explicit upper endpoint for a band of prediction degrees

Let the generators be powers of a fixed nontorsion algebraic unit $\alpha$, with $H=\ln M(\alpha)\le1/100$. Move the marked site to zero and let both ends tend to infinity. Write $`m_0`$ for the limiting full-word posterior and set

~~~math
   f=\phi(m_0),\qquad B=\mathbb E f^2,\qquad
   b_j^*=\sum_{|S|=j}\widehat f(S)^2,\qquad
   \kappa=\frac{\pi^2}{2\mathrm e},\qquad E=e^{-\kappa/H}.
~~~

**Theorem.** For every fixed $\delta,\varepsilon>0$, at all sufficiently small $H$ depending only on these parameters,

~~~math
      \boxed{\displaystyle
       B\ge\delta E\quad\Longrightarrow\quad
          \sum_{(\kappa/2-\varepsilon)/H\le j\le(\kappa+\varepsilon)/H}
                        b_j^*\ \ge c_{\delta,\varepsilon} E .}       \tag{7}
~~~

Here $`c_{\delta,\varepsilon}>0`$ is uniform in degree and signature. The upper endpoint constant can be chosen independently of $\delta$. The assertion makes no claim of optimality at either endpoint. In the [alternative for an entropy deficit](an-abel-inequality-for-the-degrees-of-the-predictions.md#localizing-the-exceptional-predictions-to-a-band), this replaces the earlier unspecified upper endpoint when the variance is too small to account for the deficit.

We need a thinned version of the erasure bound. With $G=\phi$, write $`U_\infty(q)`$ for the limit of $U(q)$ as both ends recede. At $9/10\le q\le1$,

~~~math
     U_\infty(q)\le
        \frac{2}{q(\exp(\pi^2q(r-1)e^{-2rH})-1)}
                   \ll e^{-\kappa q/H},\qquad
                   r=1+\lfloor1/(2H)\rfloor .                         \tag{8}
~~~

Existence follows by coupling the masks on the two-sided tape. With a site fixed, adding independent bits to its left or right decreases its information for each mask, and shifting all powers by the same amount leaves the information unchanged.

For (8), the scalar bound for the mean collision factor is

~~~math
              1-q\sin^2 t\le e^{-q t^2}
                     \qquad (|t|\le\pi/2,\ 9/10\le q\le1).           \tag{9}
~~~

To prove it when $`q<1`$, the derivative of $-\ln(1-q\sin^2 t)-qt^2$ for $`0<t<\pi/2`$ has the sign of

~~~math
        q-\frac{1-\sin(2t)/(2t)}{\sin^2 t}
                 =q-2\int_0^1\left(\frac{\sin(ut)}{\sin t}\right)^2\,du .
~~~

The integrand is nondecreasing in $t$ since $s\cot s$ decreases on this interval. Therefore the minimum occurs at an endpoint. At zero the function vanishes and at $\pi/2$ it is positive since $-\ln(1-q)-q\pi^2/4>0$ at $q=9/10$ and increases thereafter. Use continuity for (9) at $q=1$.

Now retain **all** sites independently at rate $q$. For a length $n$ divisible by $re$ with $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^{re})]$, use the $r$ groups of $e$ residue classes from the [one-group erasure estimate](../2026-12-18/an-exponentially-narrow-first-bit-transition.md#variance-after-erasing-one-group). Let $Y$ be the masked sum and $A$ the random mask in this experiment. Conditional on $A$, revealing the bits of one group leaves the sum of the remaining groups up to translation. Its mean collision probability is the Haar integral of the product of the factors in (9) on sites outside this group, by independence. The same Hölder and reflected Gaussian argument as in that estimate applies with variance parameter $\sigma^2=q(r-1)/2$, since raising (9) to the power $r-1$ gives $e^{-2\sigma^2 t^2}$. It follows from the negative log of this mean collision probability that for each group $L$,

~~~math
      \mathsf H(Y\mid A,B_L)\ge
          nH-\frac{2n}{r(\exp(\pi^2 q(r-1)e^{-2rH})-1)} .
~~~

Here $`B_L`$ denotes the bits in that group whether retained or not. Summing the information of the groups gives an upper bound for the sum of individual bit informations, by independence given the mask. Each individual information is $q$ times the information when that bit is included, hence at least $`qU_\infty(q)`$. The full entropy is at most $`nH+O_\alpha(\ln(2n))`$ by the support bound. Divide by $n$ and pass to the limit for the first inequality in (8). The second uses $\pi^2(r-1)e^{-2rH}\ge\kappa/H-8$ from the same erasure estimate.

For the full word we may pass to the limit in its Walsh sums in (1) by [interior convergence in squared norm](variance-and-the-information-in-several-superposed-words.md#the-exact-walsh-formula-at-an-interior-site), since $\phi$ is bounded and continuous. For the masked word use $M(q)\le(\ln2)U(q)$. Equation (1) implies

~~~math
      \sum_j q^j b_j^*
            \ge \frac{q B^2}{(\ln2)U_\infty(q)}
            \gg_\delta E \exp(-\kappa(1-q)/H)                         \tag{10}
~~~

under the hypothesis of (7), since $`q^{|S|}\ge q\cdot q^{|S\setminus\{0\}|}`$. Take $q=1-tH$ at large fixed $t$. The terms above $(\kappa+\varepsilon)/H$ contribute at most $B e^{-(\kappa+\varepsilon)t}\ll E e^{-(\kappa+\varepsilon)t}$ by (8) at one. Choose $t$ sufficiently large depending on $\delta,\varepsilon$ to make this less than half the lower bound and then take $H$ small enough for $q\ge9/10$.

Finally the [low degree estimate](an-abel-inequality-for-the-degrees-of-the-predictions.md#localizing-the-exceptional-predictions-to-a-band) bounds the whole mass below $(\kappa/2-\varepsilon)/H$ by $o(E)$. Explicitly, for $z$ fixed close enough to one, the cube inequality and $0\le f\le1$ give the bound

~~~math
      z^{-(\kappa/2-\varepsilon)/H} U_\infty(1)^{2/(1+z)}=o(E)
~~~

since $\kappa(1-z)/((1+z)\ln(1/z))\to\kappa/2$. This proves (7). Neither (7) nor (2) supplies a lower bound for $B$ or for $\mu(1)/\mu(q)$ at all eligible inputs. The required uniform exponential growth remains open.
