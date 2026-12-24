# Predicting the positions of a small binary sumset in reverse order

## Two predictions using the same coefficients

Take $`y_0,\ldots,y_{n-1}`$ in an abelian group. For positions $I$ write $H(I)$ for Shannon entropy in nats of the sum of independent fair bits times the corresponding $`y_i`$. Let $S(I)$ be the natural log of the number of distinct sums. Thus $H(I)\le S(I)$.

Suppose we have real coefficients $`u_j`$ with $`u_0=1`$ such that

~~~math
  \sum_{j=0}^{n-i-1} e_j y_{i+j}=0
       \quad\Longrightarrow\quad
  \sum_{j=0}^{n-i-1} e_j u_j=0
 \quad (0\le i\lt n,\ e_j\in\{0,\pm1\}).
                                                                    \tag{1}
~~~

This is a finite linear system. Choose $W>0$ with $`\sum_{j=1}^{n-1}u_j^2\le W`$. Put

~~~math
    Z_i(I)=\sum_{j>i,\ j\in I}u_{j-i}^2,\quad
    f(z)=\frac{(1+t)\ln(1+t)+(1-t)\ln(1-t)}{2},
          \qquad t=(1+z)^{-1/2},
~~~

using $0\ln0=0$. The first prediction concerns a bit when the sum and all earlier bits are known. It gives

~~~math
                     H(I)\ge\sum_{i\in I} f(Z_i(I)).                 \tag{2}
~~~

The second predicts the positions of $I$ before we see any bits or sums. Generate the set from $n-1$ down to zero with conditional odds $`(Z_i+\lambda)/W`$ for including $i$, where $\lambda>0$. Write $\mathbb Q$ for this law. For every $k>0$, put

~~~math
    m_k=\inf_{z\ge0}(z+\lambda)e^{k f(z)} .
~~~

**Finite bound.** With no asymptotic hypotheses,

~~~math
 \boxed{\displaystyle
    \sum_{I\subseteq[0,n)}
           \left(\frac{m_k}{eW}\right)^{|I|}
                e^{-k H(I)}\le \exp(n\lambda/W).}                   \tag{3}
~~~

There is no need to evaluate a moment on a character space. The two steps work directly with the binary equalities. A small sumset requires enough information about its bits. The corresponding masks must be likely enough under one common sampling law. We will see that this law identifies a region of the full list accounting for almost the entire rare sample.

### Proof

Write the bits as independent signs $`X_i`$ by the map $`B_i\mapsto 2B_i-1`$, but keep the original binary sum $Y$. For each $i\in I$ let $`m_i`$ be the mean of $`X_i`$ conditional on $Y$ and all earlier signs. By (1),

~~~math
                  T_i=X_i+\sum_{j>i,\ j\in I}u_{j-i} X_j
~~~

is known under this conditioning. Independence gives $`\mathbb E[m_iT_i]=\mathbb E[X_iT_i]=1`$ and $`\mathbb E T_i^2=1+Z_i`$. Hence $`\mathbb E m_i^2\ge(1+Z_i)^{-1}`$. The information gain for this bit is the expectation of $`\sum_{l\ge1}m_i^{2l}/(2l(2l-1))`$, by the binary entropy formula. Jensen gives at least $`f(Z_i)`$. The chain rule sums the gains to $H(I)$. This proves (2).

Now $`\sum_{0\le i<n}Z_i\le W|I|`$ by reversing the order of summation. Thus

~~~math
 \begin{aligned}
  \mathbb Q(I)
      &=\prod_{i\in I}\frac{Z_i+\lambda}{W}
                \prod_{i\lt n}\left(1+\frac{Z_i+\lambda}{W}\right)^{-1}
      \\ &\ge e^{-n\lambda/W}
            \left(\frac{m_k}{eW}\right)^{|I|}e^{-kH(I)} .
 \end{aligned}                                                      \tag{4}
~~~

Sum over $I$.

### Coefficients for the prime cycle

Use the [retained powers at a minimizing pair](the-number-of-small-binary-sumsets-below-the-growth-scale.md#lists-covered-by-the-formula) under failure of uniform growth. Their binary equalities agree with those at a nontorsion unit $\beta$ of log measure $`h_0`$. Let $\Pi$ project in real $`\ell^2(\mathbb N_0)`$ onto the span of the real and imaginary parts of the sequences $`(z^j)_{j\ge0}`$ for contracting conjugates $z$. Take

~~~math
     a=1-e^{-2h_0},\qquad u_j=(\Pi e_0)_j/a,\qquad
                   W=1/a-1.
~~~

The [projection identities](../2026-12-19/a-common-space-of-dimension-below-the-log-count-for-tight-masks.md#a-prediction-from-the-previous-digits-of-a-return) give $`u_0=1`$, $`|u_j|\le1`$ and $`\sum_{j\ge1}u_j^2=W`$. Every signed zero reading lifts, proving (1) by division by the first power and evaluation at each contracting conjugate.

Alternatively, at the prime solve (1) with $`u_0=1`$, $`|u_j|\le1`$, minimizing $`\sum_{j=1}^{n-1}u_j^2`$. The preceding construction ensures feasibility and an upper bound on the minimum. Put $h=S([0,n))/n$. Then $`h\sim h_0\to0`$. By (2) and $f(z)\ge1/(2(1+z))$, **every** feasible choice satisfies $h\ge1/(2(1+W))$. Consequently the finite minimum also satisfies

~~~math
                            W\sim 1/(2h).                            \tag{5}
~~~

## Sharp count and a rule to find the outside positions

Suppose $h\to0$, (1) and (5) hold, $`|u_j|\le1`$ and

~~~math
     L=\ln(nh/b)\to\infty,\qquad L=o(b),\qquad hL\to0 .
~~~

Take $d=b/L$, $\tau>0$ fixed and write $w=\min(1,\tau)$. In this note $d$ counts bits. For a uniform $b$-set $I$ put

~~~math
   E=\{H(I)\le\tau d\ln2\}\quad\text{or}\quad
   E=\{S(I)\le\tau d\ln2\}.
~~~

Then

~~~math
  \frac1b\ln\Pr(E)\le -L-\ln L+\ln(\ln2)+\ln w+\tau/w-1+o(1).
                                                                    \tag{6}
~~~

At the retained powers equality holds up to $o(1)$, by the [interval construction](the-number-of-small-binary-sumsets-below-the-growth-scale.md#lower-bound-by-a-segment-and-outside-sites). It requires just the prefix support bounds there. Thus (3) gives an elementary alternative upper proof for these two statistics.

**Structure at equality.** Suppose (6) is sharp to $o(1)$. Define

~~~math
      T=\frac{L}{2w\ln2},\qquad m=\frac{bW}{T}\sim\frac{w d\ln2}{h},
       \qquad V=\{0\le i\lt n:Z_i\ge T/2\}.
~~~

With high probability given $E$,

~~~math
 \boxed{\begin{aligned}
        |V|&=(1+o(1))m,\qquad |I\cap V|=(1-o(1))b,
        \\ \sum_{0\le i\lt n}|Z_i-T1_V(i)|&=o(bW),
        \\ \#\{i\in I:Z_i\le e^{-\gamma L}\}
                 &=(\tau-w+o(1))d\qquad(0<\gamma<1).
 \end{aligned}}                                                      \tag{7}
~~~

Here $\gamma$ is any fixed constant. Moreover the set $V$ is nearly invariant under the distribution of offsets given by the same coefficients,

~~~math
 \boxed{\displaystyle
       \sum_{j=1}^{n-1}\frac{u_j^2}{W}
                    |V\mathbin\triangle(V+j)|=o(m).}                 \tag{8}
~~~

Use ordinary integer shifts. Each conclusion holds with conditional probability of error at most $e^{-c b}$ at any fixed positive tolerance, with $c>0$ depending on the tolerance and fixed parameters. The same conclusions hold for a uniform member of **any** subfamily of $E$ losing $\exp(o(b))$ in size.

For the support condition at the retained powers and $\tau>1$ the tiny-score sites in (7) agree up to $o(d)$ changes with the [outside set defined by equalities of sums](which-positions-can-change-without-changing-the-binary-sum.md#recovering-the-partition-under-either-conditioning). Thus we may use a single backward pass after fixing the coefficients. Below we give a test that only uses the finite minimum in (5).

## The scalar estimate

Set

~~~math
     \lambda=e^{-L}/L,\qquad k=\frac{L+4\ln L}{w\ln2},
      \qquad T'=\frac{k}{2},\qquad
     D(z)=\ln(z+\lambda)+k f(z)-\ln T'-1.
~~~

Then $\inf D(z)=o(1)$. For $0\le z\le L^{-4}$ the binary entropy formula gives $f(z)=\ln2-O(L^{-4}\ln L)$, so $D(z)\ge 2\ln L-O(1)$. For $`L^{-4}<z<1`$ the term $k f(1)$ dominates all logarithmic costs. For $z\ge1$,

~~~math
        D(z)\ge \ln v + 1/v-1-\ln(1+1/z),
              \qquad v=(1+z)/T'.
~~~

The function $\ln v+1/v-1$ has its unique minimum zero at one and diverges at both ends. This gives the lower bound, and $z=T'$ gives the upper by $f(z)=1/(2z)+O(z^{-2})$ at infinity. In particular $D$ is bounded below by a fixed positive constant when $`|z/T-1|`$ exceeds any fixed positive tolerance, for large $L$.

Write $`p_i=(Z_i+\lambda)/(W+Z_i+\lambda)`$, the predictable inclusion probabilities. For $`|I|=b`$ put

~~~math
          B(I)=b+n\lambda/W-\sum_{i\lt n}
                           \ln(1+(Z_i+\lambda)/W)\ge0 .
~~~

Taking logs in the exact formula (4) shows that on $E$,

~~~math
 \ln\mathbb Q(I)\ge
      b\ln(T'/W)-k\tau d\ln2-n\lambda/W
              +B(I)+\sum_{i\in I}D(Z_i)+k(\tau d\ln2-H(I)).
                                                                    \tag{9}
~~~

Use $n\lambda/W=O(b/L)$ and sum, dropping the nonnegative terms and allowing $o(b)$ error for $D$. Subtraction of $\ln\binom nb=b(1+\ln(n/b))+o(b)$ gives (6). At equality the sum of $B$, $`\sum_{i\in I}|D(Z_i)|`$ and $k(\tau d\ln2-H(I))$ is $o(b)$ with the stated conditional exponential exceptions. Indeed if any contribution is at least $\epsilon b$ we save $\epsilon b-o(b)$ in the log count. Also **any** event of $\mathbb Q$-probability at most $\exp(-c b)$ has conditional probability at most $\exp(-c b+o(b))$ under the uniform law on $E$. This follows by dividing the event probability by the minimum in (9) times the count.

## The selected positions

Except for $o(b)$ selected sites, $`Z_i/T\to1`$ in the sense of concentration at each fixed tolerance. These sites together contribute $(w+o(1))d\ln2$ to (2). Using the exact formula in (4) we further have

~~~math
      \sum_{i\in I} f(Z_i)=(\tau+o(1))d\ln2 .
~~~

Indeed the last term in (9) can be replaced by $`k(\tau d\ln2-\sum f(Z_i))`$ since the $D$ terms in (9) were formed with $f$. This replacement gives equality.

For $`L^{-4}<z`$ outside any fixed neighborhood of $z/T=1$, we have $`k f(z)\le C(1+|D(z)|)`$ uniformly. To see this, on $[L^{-4},1]$ we have $D(z)\gg k$, and for $z\ge1$ use the preceding bound with $v$ and $f(z)\ll 1/(1+z)$. Hence the selected sites in this range outside the neighborhood contribute $o(d)$. Shrink the neighborhood after taking limits. It follows that $(\tau-w+o(1))d$ selected sites have $`Z_i\le L^{-4}`$, since each of these contributes $\ln2-o(1)$. On $[e^{-\gamma L},L^{-4}]$ the deficit $D(z)$ is at least $(1-\gamma)L-O(\ln L)$, so only $o(d)$ such sites can occur. This proves the last line of (7).

To identify them for the support condition, take the partition $I=J\sqcup O$ given by the [conditional law](which-positions-can-change-without-changing-the-binary-sum.md#a-conditional-law-for-the-positions-themselves). We have $S(J)\le(1+o(1))d\ln2$, $`|J|=b-\lfloor(\tau-1)d\rfloor`$. We can apply the selected-position conclusions with threshold $1+o(1)$ on the scale of $J$. Here is the count justifying this use. For uniform $J$ of that size the critical log probability equals the log probability of $E$ up to $o(b)$ by (6) with equality and $`|J|/b=1-(\tau-1)/L+O(1/b)`$. There are $\exp(o(b))$ choices of its labels in $I$. At a fixed tolerance for the tiny-site count, the proof with $w=1$ gives an exponential saving even if the threshold is enlarged from one by a sufficiently small fixed number. Indeed the right side of (9) then loses just that number times $(1+o(1))b$, and the indicated contributions to (2) can increase only by the added budget. Equivalently, if no sufficiently small fixed enlargement worked, a diagonal sequence of enlargements tending to zero would contradict the same estimates. Hence with conditional exponential exceptions only $o(d)$ sites of $J$ have tiny scores calculated on $J$. Use a slightly smaller fixed $\gamma$ on $J$ to absorb the change $`L_J=L+o(1)`$. Scores increase on passing to $I$. Use a fixed slightly smaller value of $\gamma$ on $J$ to absorb the $o(1)$ change of $L$. The count in (7) now gives the claimed agreement with $O$.

## Extending the prediction to unselected positions

Write $`X_i=1_{i\in I}`$ in this section. Under $\mathbb Q$, for any fixed rule giving coefficients $`|c_i|\le1`$ from the decisions at $j>i$, the sum

~~~math
              \sum_{i\lt n}c_i(X_i-p_i)=o(b)                            \tag{10}
~~~

has the asserted exponential exceptions on $`|I|=b`$, hence also under the conditional law by (9). Indeed for $`0<t\le1`$ the conditional exponential moment of $`t c_i(X_i-p_i)`$ is at most $`\exp(2t^2 p_i)`$ by the power series for the exponential. Successive conditioning bounds the expectation of the exponential of the total minus $`2t^2\sum_i p_i`$ by one. On $`|I|=b`$ we have $`\sum_i p_i\le b+n\lambda/W`$. Apply Markov with each sign and sufficiently small fixed $t$ for the desired tolerance.

Use $`c_i=1`$ and then the indicators of $`|Z_i/T-1|>\epsilon`$ for any fixed $\epsilon>0$. We get $`\sum p_i=b+o(b)`$ and all but $o(b)$ of that mass on sites with $`Z_i/T`$ near one. Since $`\sum_i(Z_i+\lambda)/W\le b+o(b)`$ and each term dominates $`p_i`$,

~~~math
             \sum_{i\lt n}|p_i-Z_i/W|=o(b).
~~~

Consequently the total $`Z_i`$ mass is $(1+o(1))bW$ and its part away from the indicated range is $o(bW)$. On $V$ every site has $`Z_i\ge T/2`$. This gives the size and sum assertions of (7).

## The shift estimate

Extend $X$, $p$ and $`1_V`$ by zero to $\mathbb Z$. Put

~~~math
       (K v)_i=\sum_{j=1}^{n-1}\frac{u_j^2}{W}v_{i+j}.
~~~

This operator contracts the sum of absolute values. On $[0,n)$ we have $Z=W K X$. We need to replace $X$ by $p$ in this formula in total absolute error $o(bW)$. A separate concentration bound at each site could depend on $n/b$. Instead we apply (10) once.

For small fixed $\eta>0$ let $F(0)=0$ and take $F'(x)=\min(1,\max(0,x/(\eta T)))$. Thus $`F(x)\ge x_+-\eta T/2`$ and $F'$ is $1/(\eta T)$-Lipschitz. Keep partial sums $`D_i`$ of the contributions to $W K(X-p)$ on $`0\le i<n`$, starting at zero. Just before revealing $`X_j`$, take in (10)

~~~math
                  c_j=\frac1W\sum_{0\le i\lt j}u_{j-i}^2 F'(D_i).
~~~

These are predictable and between zero and one. Taylor's inequality summed over the updates and $`u_l^4\le u_l^2`$ give, for the final $`D_i`$,

~~~math
        \sum_{i\lt n}F(D_i)
              \le W\sum_j c_j(X_j-p_j)
                  +\frac{W}{2\eta T}\sum_j (X_j-p_j)^2=o(bW).
~~~

The sum of squares is at most $`b+\sum p_j`$. On $V$ it follows that $`\sum(D_i)_+\le o(bW)+\eta T|V|/2`$. Off $V$ in the interval use $`(D_i)_+\le Z_i`$ and (7). Send $\eta$ to zero. Outside the interval $KX$ has mass $o(b)$ because its full mass is at most $b$ and its mass inside is $b+o(b)$. Finally $Kp$ also has full mass at most $b+o(b)$. Therefore $`\|KX-Kp\|_1=o(b)`$.

By (7), $KX$ and $p$ both differ from $`(T/W)1_V`$ by $o(b)$ in this norm. Thus $`\|K1_V-1_V\|_1=o(m)`$. The weights of $K$ sum to $1-o(1)$ since $`\|KX\|_1=b+o(b)`$. The left side of (8) is at most $`2\|K1_V-1_V\|_1`$ by counting on $V$, proving the claim.

## Quantitative bounds at the retained powers

On the retained inputs the error in (6), with equality, is

~~~math
               2(\tau/w-1)\frac{\ln L}{L}+O_\tau(1/L).               \tag{11}
~~~

In (7)–(8) one can replace the relative errors $o(1)$ by $`O_\tau(L^{-1/2})`$ at conditional exceptional probability $`\exp(-\Omega_\tau(b/L))`$. In the last line of (7) the error is in units of $d$ and the constants can also depend on $\gamma$. This quantitative assertion is for the whole conditioned family.

Indeed the [lift estimates](the-number-of-small-binary-sumsets-below-the-growth-scale.md#lists-covered-by-the-formula) give $hL^A\to0$ and $`f_0\ln(4n)=o(b/L^A)`$ for every fixed $A$, with $`f_0`$ the powered degree. The upper box bound $`nh\le n h_0+f_0\ln(4n)`$, the lower bound $h\ge 1/(2(1+W))$ and $`W\le1/(e^{2h_0}-1)`$ give $2hW=1+o(L^{-A})$ and $`h_0/h=1+o(L^{-A})`$ for the two choices above.

Keep $\lambda$ but take $k=(L+2\ln L+10)/(w\ln2)$ in the proof. On $[0,L^{-4}]$ we now have $D(z)\ge1$. On $z\ge1$ the earlier lower bound is at least $`-O_\tau(1/L)`$, since on $v\in[1/2,2]$ we have $`1/z=O_\tau(1/L)`$, and outside that interval the lower bound is positive for large $L$. More precisely for constants $c,C>0$ depending only on $\tau$,

~~~math
        D(z)\ge c\min\{1,|z/T'-1|^2\}-C/L .
~~~

This follows from the quadratic minimum at $v=1$. In the upper bound the new terms are

~~~math
     (\tau/w)(2\ln L+10)/L-\ln(1+(2\ln L+10)/L)+O_\tau(1/L),
~~~

as claimed. For the lower bound take $l=\lfloor(\tau-w)d\rfloor$ outside sites and the remaining $b-l$ sites in a prefix of length

~~~math
            m_0=\left\lfloor\frac{w d\ln2-f_0\ln(4n)}{h_0}\right\rfloor .
~~~

Every sample satisfies the support condition by the embedding box. Here $`m_0/n=(1+o(1/L))w\ln2\,e^{-L}/L`$ and $`b/m_0=o(1/L)`$. The log hypergeometric probability divided by $b$ equals

~~~math
      (1-l/b)\ln(m_0/n)+b^{-1}\ln\binom bl+o(1/L).
~~~

Indeed the error from sampling without replacement is $`O(b/m_0)`$ and the outside log term costs $`O(m_0/n)`$. The binomial term is $`(\tau-w)\ln L/L+O_\tau(1/L)`$. Together these give (11), since $w=1$ when $l>0$.

Thus the total positive deficit in (9) is $`O_\tau(b/L)`$ with the asserted exceptions. Transfer from $\mathbb Q$ costs at most $`\exp(O_\tau(b/L))`$. By Cauchy–Schwarz,

~~~math
       \sum_{i\in I}\min(1,|Z_i/T-1|)=O_\tau(b/\sqrt L).
~~~

The sites with $`|Z_i/T-1|>1/2`$ number $`O_\tau(b/L)`$. Among these the portion with $`Z_i>L^{-4}`$ contributes $`O_\tau(b/L^2)`$ to (2), by the bound on $k f$. The others cost $\ln2+O(L^{-4}\ln L)$ each. In the range $`|Z_i/T-1|\le1/2`$, the sum of $f$ is $`w d\ln2+O_\tau(d/\sqrt L)`$ by the preceding display and the expansion of $f$. Since the exact last term in (9) costs $`O_\tau(b/L)`$, this gives the tiny-score count with the stated error, using also $`D(z)\gg_\gamma L`$ on $[e^{-\gamma L},L^{-4}]$.

For (10) a tolerance $C b/\sqrt L$ with sufficiently large $C$ beats the transfer cost by choosing $t$ proportional to $C/\sqrt L$. Apply it to the constant one and to $`\min(1,|Z_i/T-1|)`$. The resulting bound for the latter sum with weights $`Z_i/W`$ implies the desired total absolute error, since on $V$ we have $`|Z_i-T|\le2 Z_i\min(1,|Z_i/T-1|)`$ and outside $V$ the minimum is at least $1/2$. For the smoothing argument take $\eta=1/\sqrt T$ and the same tolerance in (10). All errors there are $`O_\tau(bW/\sqrt L)`$ before division by $W$, giving (8) at the stated rate.

## A finite test using a single backward pass

Use the dyadic indices, minimizing pairs, small-rate alternative, retained strides and $b$ in the [prime-cycle test](the-number-of-small-binary-sumsets-below-the-growth-scale.md#a-sufficient-inequality-entirely-in-the-prime-cycle). Work at $\tau=1$. Solve (1) with $`|u_j|\le1`$ by minimizing the sum of squares as above. On the small-rate branch require feasibility, $W>0$, $1\le b\le n$ and $L>1$ at the chosen input. Set $T=L/(2\ln2)$ and for each $b$-set compute

~~~math
         R(I)=\frac1{bW}\sum_{i=0}^{n-1}
                           \min\{Z_i(I),|Z_i(I)-T|\}.
~~~

A sufficient inequality for uniform exponential growth is that for some function $g(L)\to\infty$, the family of $b$-sets with $H(I)\le d\ln2$ is nonempty and

~~~math
               \mathbb E[R(I)\mid H(I)\le d\ln2]\ge g(L)/\sqrt L .       \tag{12}
~~~

Require this on the small-rate branch for one permitted choice at each sufficiently large index in a set of divergent reciprocal sum. Indeed $0\le R(I)\le1$ and its numerator is exactly the second line of (7). The conditional mean of $R(I)$ is $O(1/\sqrt L)$ by the quantitative estimate. Thus failure of uniform growth rules out (12) uniformly at all sufficiently large retained indices, whose complement has finite reciprocal sum. The same test works with $S$ in place of $H$. Proving the positive lower bound in (12) remains open.

## Which finite assertion this would prove

The target here is an absolute $c>0$ with at least $\exp(c n)$ sums on the first $`n=\lceil\log_2 p\rceil`$ powers for every sufficiently large prime and every multiplier of order at least $n$. To check sufficiency against [Breuillard and Varjú, Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3), write all logs in that theorem to base two. For an odd prime, polynomials of degree at most $`\lfloor\log_2 p\rfloor`$ give exactly these $n$ positions. The order cutoff $`(\log_2 p)(\log_2\log_2\log_2 p)`$ eventually exceeds $n$. For any fixed $`0<\delta<c/\ln 2`$ our target therefore leaves only finitely many $\delta$-bad primes. This supplies the required $`O_\epsilon(X^\epsilon)`$ count for every $\epsilon>0$. The published statement allows the exponent $\delta$ to depend on $\epsilon$ and allows exceptional primes. The step using the minimum over **all** inputs here relies on the [local bound at every prime](../2026-12-19/the-full-small-measure-constant-for-binary-sums-at-every-prime.md) in this repository.
