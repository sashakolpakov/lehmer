# Separating the entropy costs of starts and offsets

## A fractional moment through the exponent three halves

Let $\alpha$ be a nontorsion algebraic unit of degree $D$ and log Mahler measure $H\to0$. Write $L=\ln(1/H)$. Assume the [fourth moment of the contracting projection](a-large-progression-of-angular-shifts-from-additive-energy.md#statement) satisfies $\rho\ge L^{-4}$. Take

~~~math
              D\le nH,\qquad d=\ln(nH/r),\qquad
                       d/L\to b\in(0,1].
~~~

Give the $r$-subsets $A$ of the integer sites in $[0,n)$ any law and put

~~~math
      Z=\sum_{i\in A}\alpha^i,\qquad
      \mathcal D=\ln\binom nr-\mathsf H(A).
~~~

We have, uniformly over the source law,

~~~math
 \boxed{\displaystyle
         \mathsf H(A\mid Z)\le
           \max\{L/d,2\}\mathcal D+o(rL).}                            \tag{1}
~~~

Thus for the class sizes $`b_y`$ of $r$-sets with sum $y$ and $\tau=\min(d/L,1/2)$,

~~~math
 \boxed{\displaystyle
      0\le\ln\left(\binom{n}{r}^{-1}\sum_y b_y^{1+\tau}\right)=o(rd).}     \tag{2}
~~~

Indeed take the probability of each subset proportional to $`b_y^\tau`$ at its sum. The logarithm in (2) is then $\tau\mathsf H(A\mid Z)-\mathcal D$. One may also take $\tau=\min(b,1/2)$ by $\ln\binom nr=O(rL)$.

For $`0<b\le1/2`$ this gives the coefficient $1/b+o(1)$ in (1), improving the [two separate charges for missed starts](recovering-sparse-subsets-from-many-angular-shifts.md#counting-the-hidden-offsets-only-once). The proof charges a failure of the covariance test to the distribution of the starts. A weak observed signal can make a start expensive to describe. We charge that cost to the conditional distribution of its offset after **all** starts are fixed.

## A vector reading with small balls

Use the [box of simultaneous shifts](a-large-progression-of-angular-shifts-from-additive-energy.md#statement), with the [root selection and operators](a-power-saving-from-several-angular-shifts.md#the-operators-and-their-adjoints) there. Denote the box of integer offsets by $\mathcal B$, its cardinality by $B$, the selected log mass by $h$ and the distinguished shift by $m$. We have

~~~math
     \ln B=L+o(L),\qquad h=H\exp(-o(L)),\qquad
                 m+\max\mathcal B\le n\exp(o(L)).
~~~

The last estimate follows as in [the random start construction](recovering-sparse-subsets-from-many-angular-shifts.md#giving-each-occurrence-a-random-start), using $D\le nH$.

Write $T$ for the grid operator, $`u_s`$ for the residue vectors and

~~~math
             U_i=e^{-(i/m)T}u_{i\bmod m}.
~~~

These give an additive reading of the powers, valid also at negative indices. There is one contraction $R$ with $`U_i=R^i U_0`$ and $`\|U_0\|=\sqrt 2`$. Indeed $R$ is the product of $e^{-T/m}$ with the commuting unitary that multiplies cell $a$ by $e^{2\pi\mathrm i a/m}$. For any unit vector $w$,

~~~math
                 \sum_{i\ge0}|\langle w,U_i\rangle|^2\ll1/h.          \tag{3}
~~~

This is the [integral and derivative estimate for a scalar reading](recovering-sparse-subsets-from-many-angular-shifts.md#one-reading-which-detects-a-whole-box), whose proof works for any $w$.

There is an orthogonal projection $P$ of rank $\exp(o(L))$ for which $`V_i=P U_i`$ satisfies

~~~math
 \begin{aligned}
       &\max_{p\in\mathcal B}\|V_p-U_p\|\le e^{-2L},
       \qquad \sum_{i\ge0}\max_{p\in\mathcal B}\|V_{i+p}\|^2
                                  \le H^{-1}\exp(o(L)),
       \\ &\sup_y\#\{p\in\mathcal B:\|V_p-y\|\le a\}
                         \ll 1+a/h \quad(e^{-L}\le a\le 1).
 \end{aligned}                                                        \tag{4}
~~~

To see the first line, let $g\ll(\ln L)^6$ be the number of generators and let $`Q_i`$ denote their commuting logarithms times the corresponding box lengths. Thus $`\|Q_i\|\ll\exp(-L^{3/5})`$ and $`U_p=\exp(\sum_i x_iQ_i)U_0`$ for some $`0\le x_i\le1`$. Take the span of the vectors

~~~math
         \left(\prod_i Q_i^{k_i}\right)U_0,\qquad
                       \sum_i k_i\le\lceil 100 L^{2/5}\rceil.
~~~

Its dimension is $\exp(o(L))$ and the omitted Taylor series has norm below $e^{-2L}$. Also $`U_{i+p}=\exp(\sum_l x_l Q_l)U_i`$ by the shift formulas. For each unit row $w$ of the projection in orthonormal coordinates, majorize the maximum of its absolute reading by the series of absolute values. The triangle inequality in $\ell^2(i\ge0)$ and (3) bound the norm of that majorant by

~~~math
                   O(h^{-1/2})\exp\left(\sum_l\|Q_l\|\right).
~~~

Square and sum over the rows.

For the second line of (4), take all offsets in the ball and subtract the smallest offset $`p_0`$, obtaining a set $E$ of nonnegative integers containing zero. For $q\in E$ we have $`\|R^qU_{p_0}-U_{p_0}\|\le4a`$. Since $`\|U_{p_0}\|\ge1`$ by the box formula, every $q$ in the $k$-fold sumset $kE$ has

~~~math
      \|U_{p_0+q}-U_{p_0}\|\le4ka\le1/2
~~~

when $k=\lfloor1/(8a)\rfloor$ and $a\le1/8$. Apply (3) in the direction $`U_{p_0}`$ to get $`1+k(|E|-1)\le|kE|\ll1/h`$, where the first inequality is the ordinary integer sumset bound. For $a>1/8$ use (3) and $`U_p=U_0+o(1)`$ for every offset. This proves (4).

## Two parts of the relative entropy

Independently assign each occurrence at $i\in A$ a uniform offset $p\in\mathcal B$ and start $j=i-p$. Use $N$ consecutive starts as in the random start construction, so $m\mid N$ and $n\le N\le n\exp(o(L))$. Let $`K_j`$ count starts and randomly order the offsets at each start uniformly. Denote this ordered table by $W$. In particular

~~~math
         \mathsf H(W\mid Z)\ge\mathsf H(A\mid Z)+r\ln B.              \tag{5}
~~~

Under the reference law the counts are independent Poisson of mean $t=r/N$, with independent uniform offsets in their lists. Write $`\mathcal D_K`$ for the relative entropy of the actual counts with respect to those Poisson counts, and $`\mathcal D_p`$ for the mean conditional relative entropy of their ordered offsets given $K$ with respect to the uniform lists. Then

~~~math
      \mathcal D_K+\mathcal D_p=r+r\ln(N/r)-\mathsf H(A)
                              =\mathcal D+o(rL).                     \tag{6}
~~~

Indeed the common factor $`1/\prod_j K_j!`$ in the two probabilities cancels because actual pairs are distinct. We use $\ln\binom nr=r\ln(n/r)+O(r)$.

Apply the [moving covariance rule](a-power-saving-from-several-angular-shifts.md#processing-the-starts) to the starts in decreasing order, translated to begin at zero. Let $`D_j`$ indicate failure for a first occurrence at $j$, tested even when the start is empty. This uses only the counts at larger indices. Let

~~~math
          U=\sum_j\big(K_j-\mathbf1_{\{K_j>0,\ D_j=0\}}\big).
~~~

It bounds the number of occurrences left unselected. By (8)–(10) of that rule and the [predictable Poisson count estimate](recovering-sparse-subsets-from-many-angular-shifts.md#entropy-cost-of-a-failed-separation-or-a-missed-flag),

~~~math
 \sum_j D_j\le r H^{-1}\exp(o(L)),\qquad
   d\,\mathbb E U\le\mathcal D_K+o(rL),\qquad
      \mathsf H(W\mid K,Z)\le (\ln B)\mathbb E U+O(r).               \tag{7}
~~~

For the middle bound use only $`D_j`$ in the predictable test. Under the reference law the conditional log moment at $\omega=d-o(L)$ of the summand is at most $`te^\omega D_j+Ct^2e^\omega`$. Subtract these compensations in the exponential and iterate. Choose $d-\omega=o(L)$ large enough to make their expected sum under the actual law $O(r)$ by the first bound. Relative entropy on counts alone gives the claim. For the last bound the rule gives at most $C^r B^U$ ordered offset lists for fixed counts and target.

## Graded scores

At each $j$ write the observed vector reading of $\alpha^{-j}Z$ as $`P_j+C_j+F_j`$ for the parts from earlier starts, this start and later starts, respectively. Use the [sample and noisy past measurements](recovering-sparse-subsets-from-many-angular-shifts.md#detecting-likely-starts-with-a-noisy-measurement-of-the-past) with these vectors. Sample each occurrence independently with probability $\eta=L^{-2}$, disclose the multiset of sampled pairs $M$, and let $`\widetilde F_j`$ be $1/\eta$ times the sampled part of $`F_j`$. Put

~~~math
       \sigma_j^2=\eta^{-1}\sum_{k>j}K_k
                   \max_{p\in\mathcal B}\|V_{k+p-j}\|^2 .
~~~

This depends only on later **counts**. By (4),

~~~math
   \mathbb E(\|F_j-\widetilde F_j\|^2\mid W)\le\sigma_j^2,
      \qquad \sum_j\sigma_j^2\le rH^{-1}\exp(o(L)).                   \tag{8}
~~~

Give the noisy probes $`Y_j=P_j+G_j`$, with independent Gaussian noises of covariance $vI$ on the range of $P$, and $v=H^{-1}\exp(o(L))$ chosen at least the upper bound in (8) divided by $r$ and at least $2/\eta$. Draw $`\widehat P_j`$ from the actual law of $`P_j`$ conditional on $`Y_{<j}`$ alone, using fresh independent seeds $`T_0`$. Put

~~~math
         S_j=P_j+C_j+F_j-\widehat P_j-\widetilde F_j .
~~~

These scores are known from $Z$ and the observations $`O=(M,Y,T_0)`$. We have

~~~math
     I(W;O\mid Z)=o(rL),\qquad
          \mathbb E\sum_j\min(1,\|S_j\|^2)\le rH^{-1}\exp(o(L)).       \tag{9}
~~~

Indeed $\mathsf H(M)=O(r/L)$ as in the cited proof. Estimating $`C_j`$ by the scaled sampled value has total mean square error at most $2r/\eta$. The conditional Gaussian comparison using the estimates for $`C_j,F_j`$ gives $I(W;Y\mid Z,M)=O(r)$. For the score estimate, two Gaussians with covariance $vI$ have squared total variation distance at least $`c\min(1,\|x-x'\|^2/v)`$ for means $x,x'$, by projecting along their difference. Conditional on $`Y_{<j}`$, use the triangle inequality through the mixture law and Pinsker's inequality as in the scalar proof. Thus

~~~math
   \sum_j\mathbb E\min(1,\|P_j-\widehat P_j\|^2)
                     \ll v I(W;Y)\ll vrL .
~~~

Here $\mathsf H(W)\le\ln\binom{N+r-1}{r}+r\ln B\ll rL$ by counting the possible start counts and ordered offsets. Use (8) and at most $r$ nonempty starts for the $`C_j`$ terms. This proves (9).

For each occupied start with $`D_j=0`$ define

~~~math
   z_j=\min\{d/2,\ \ln^+(1/\|S_j\|),\ \ln^+(1/\sigma_j)\},
~~~

using infinity for a zero denominator. Set $`z_j=0`$ elsewhere. Then

~~~math
          \mathsf H(K\mid Z)\le rL+2\mathbb E\sum_j z_j+o(rL).        \tag{10}
~~~

To see this, given $Z,O$, read the counts in decreasing order. Take

~~~math
        a_j=c_H H\max\{e^{-d},D_j,\min(1,\|S_j\|^2),
                                              \min(1,\sigma_j^2)\}
~~~

with $`0<c_H\le1`$, $`\ln(1/c_H)=o(L)`$, chosen to have $`\mathbb E\sum_j a_j\le r`$ by (7)–(9) and $N/n\le\exp(o(L))$. Use a reference law giving probability $`a_j/(1+a_j)`$ to positivity and, given positivity, a geometric law of mean $H$ on the nonnegative integers for the excess above one. Each excess costs $L+O(1)$ per occurrence plus $O(1)$ per occupied start. The log cost for a positive indicator, beyond the normalization, is $`L+2z_j+o(L)`$. This gives (10) by (9).

## A weak signal costs offset entropy

The key further estimate is

~~~math
                    \mathbb E\sum_j z_j\le\mathcal D_p+o(rL).         \tag{11}
~~~

Fix all counts and all independent Gaussian noises and prediction seeds. In **increasing** order of starts expose all ordered offsets. Immediately before the last offset $p$ at each occupied start $j$, the vector

~~~math
                y_j=\widehat P_j-P_j-(C_j-V_p)
~~~

is known, because $`\widehat P_j`$ uses only earlier probes and its independent seed. No sampled pairs or future offsets are used. Set

~~~math
             q_j=\min\{d/2,\ \ln^+(1/\|V_p-y_j\|)\}.
~~~

By (4), under a fresh uniform offset the probability of $`q_j\ge u`$ for $`0<u\le d/2`$ is at most $\exp(o(L)-u)$ uniformly over the center. Indeed $d/2\le L$ eventually and $Bh=\exp(o(L))$. Integration gives $`\mathbb E_{p}\exp(q_j)\le\exp(o(L))`$. The conditional relative entropy inequality at each last offset and the chain rule imply

~~~math
                  \mathbb E\sum_{j:K_j>0}q_j\le\mathcal D_p+o(rL).
~~~

The seeds and noises fixed at the start are independent of the table, so they do not alter this budget.

Finally, conditional on $W$, the probability that $`\|F_j-\widetilde F_j\|>L\sigma_j`$ is at most $L^{-2}$ by (8). Outside this event

~~~math
       \|V_p-y_j\|\le\|S_j\|+L\sigma_j\le(1+L)e^{-z_j}
                       \qquad(z_j>0).
~~~

Thus $`z_j\le q_j+\ln(1+L)`$ there. The exceptional events cost $O(rd/L^2)$ in expectation over occupied starts. This proves (11).

Combine (5), (7), (10) and (11). The result is

~~~math
       \mathsf H(A\mid Z)\le (L/d)\mathcal D_K+2\mathcal D_p+o(rL).
~~~

Equation (6) gives (1). The fourth moment hypothesis is used to obtain a box of size $\exp(L+o(L))$ on which the readings lie close to a space of dimension $\exp(o(L))$. This proof leaves the case without that box open.
