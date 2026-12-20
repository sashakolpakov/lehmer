# How many sign changes fit inside one quarter?

Choose a set of positions with weight proportional to the square of its number of valid signings, penalizing each selected site in the outer quarters by a factor of $3/4$. Choose one of its valid signings uniformly. How many ways can we change signs inside the left quarter while keeping all other signs fixed?

On the long reductions forced by failure of uniform binary growth, condition on the two counts differing by more than one eighth of the set size. With exponentially high probability the answer is exponentially larger on the more populated side. We determine the sharp range of both exponents simultaneously. The proof uses the arithmetic of powers to bound the number of possible signed sums across a cut.

## The law and the conclusion

Take nontorsion algebraic units $\beta$ of degree $h$ with $H=\ln M(\beta)\to0$, where $M(\beta)$ is Mahler measure. Use widths $n$ with $h\ln(6n)=o(nH)$ and even sizes $k\sim 2nH$. A signing $\sigma$ of $W\subseteq[0,n)$ is valid if

~~~math
       \sum_{i\in W}\sigma_i=0,\qquad
       \sum_{i\in W}\sigma_i\beta^i=0,\qquad \sigma_i\in\{-1,1\}.
~~~

Let $T(W)$ be the number of such signings. The same results hold on the [long prime reductions](recovering-the-end-gaps-at-a-moving-integer-crossing.md#varying-the-width) where all ordinary binary equalities are preserved. In particular one can take $k=4q$ at the [first factorial crossing](zeros-of-the-prefix-count-at-the-factorial-crossing.md#checking-the-finite-parameters) on the sequence forced by failure of uniform growth. This argument uses the lifting unit.

Put $l=\lfloor n/4\rfloor$, $L=[0,l)$, $R=[n-l,n)$ and $C=[l,n-l)$. Write $m_I=|W\cap I|$, $M_I=H|I|$, $X=m_L$, $Y=m_R$. Draw a $k$-set with weights $(3/4)^{X+Y}T(W)^2$, then a uniform valid signing $\sigma$ on it. Let

~~~math
 t_I=t_I(W,\sigma)=\#\{J\subseteq W\cap I:
       \sum_{i\in J}\sigma_i=\sum_{i\in J}\sigma_i\beta^i=0\}.
~~~

Flipping precisely the signs on $J$ gives a bijection to valid signings that agree with $\sigma$ off $I$. This includes the empty change.

**Theorem.** Put $b=2\ln 2-1$. For each fixed $\epsilon>0$, except with probability at most $e^{-c_\epsilon k}$ for some $c_\epsilon>0$ and all sufficiently large inputs in the sequence, we have simultaneously

~~~math
 \boxed{\begin{aligned}
    m_I&\le 2M_I+\epsilon k,\qquad I=L,R,
    \\ b(m_I-M_I)_+-\epsilon k
       &\le \ln t_I\le b m_I/2+\epsilon k,\qquad I=L,R,
    \\ |m_C-8M_C/3|&\le\epsilon k,
    \\ |\ln t_C-(m_C\ln2-M_C)|&\le\epsilon k .
 \end{aligned}}                                                        \tag{1}
~~~

Every limiting choice allowed by (1) and $X+Y+m_C=k$ is attained with probability $e^{-o(k)}$ in windows of width $o(k)$, as made precise below.

In particular, condition on $8(X-Y)>k$, the [one-eighth imbalance event](the-sharp-lower-tail-and-variance-of-a-prefix-at-the-crossing.md#a-finite-inequality-using-integer-weights). For each fixed $\epsilon>0$, except with exponentially small conditional probability,

~~~math
     \boxed{\displaystyle
       \ln t_L\ge (5b/48-\epsilon)k,\qquad
       \ln t_R\le (5b/96+\epsilon)k .}                               \tag{2}
~~~

Indeed $X+Y=k/3+O(\epsilon k)$ and the imbalance requires $X\ge (11/48-O(\epsilon))k$ and $Y\le(5/48+O(\epsilon))k$. Use (1) with a sufficiently small tolerance. The conditioning event has probability $e^{-o(k)}$ by the construction below. Both constants can be approached simultaneously from inside the event. The result forces many local sign changes there. It leaves open the question of excluding the event on all sufficiently sparse prime inputs.

## Signed sums across a cut

For a valid signing record at each cut $u$ the two quantities

~~~math
     s_u=\sum_{i\in W,\ i\lt u}\sigma_i,\qquad
     z_u=\beta^{-u}\sum_{i\in W,\ i\lt u}\sigma_i\beta^i.
~~~

The first has at most $2n+1$ choices. The second is an algebraic integer since $\beta$ is a unit. At each embedding where $|\beta|\ge1$ its magnitude is at most $n$ by this formula. At all other embeddings use the negative of the sum over $i\ge u$ instead. Two different possible values differ by at least one at some embedding, since the absolute norm of their difference is at least one. Packing real intervals and complex squares of diameter below one gives at most $(C_0 n)^h$ values for an absolute $C_0$.

For an interval $I=[u,v)$ the signing restricted to $I$ therefore has a target

~~~math
      \left(\sum_{i\in W\cap I}\sigma_i,
            \sum_{i\in W\cap I}\sigma_i\beta^{i-u}\right)
        =(s_v-s_u,\ \beta^{v-u}z_v-z_u)
~~~

in a list $\mathcal L_I$ of size $e^{o(k)}$, independent of $W$. Include the zero target. Write $T_d(V)$ for the number of signings of $V\subseteq I$ with this pair equal to $d$, and

~~~math
               U_I(V)=\sum_{d\in\mathcal L_I}T_d(V).
~~~

For a fixed valid signing with local target $d$, the exact number $t_I$ equals $T_d(W\cap I)$.

## A local moment estimate with targets

Suppose $|I|/n$ has a positive limit and $m/M_I\to\lambda$ for $0\le m\le k$. Use the functions $F_r$ in the [real moment formulas (1)–(3)](the-real-moments-between-one-and-three-signings.md#the-rates). For $1\le r\le3$ put

~~~math
 G_r(\lambda)=\lambda(1-\ln\lambda)+(r-1)\lambda\ln2+F_r(\lambda),
       \qquad G_r(0)=0 .
~~~

Then

~~~math
       (H/2)^m\sum_{V\subseteq I,\ |V|=m}U_I(V)^r
                \le \exp\{M_I G_r(\lambda)+o(k)\}.                   \tag{3}
~~~

With $U_I$ replaced by $T_0$ and $m$ even, equality on this log scale holds for $\lambda>0$. Indeed this last assertion is the real moment theorem after Stirling's formula. For $\lambda=0$ the upper bound follows from $U_I(V)\le2^m$ and $\binom{|I|}m\le(e|I|/m)^m$ when $m>0$.

Here is why its upper proof applies for any single prescribed target even at odd $m$. In the [ordered signing entropy bound (5)–(9)](the-real-moments-between-one-and-three-signings.md#entropy-of-the-ordered-signings), sample sets with weights $T_d^r$ and conditionally independent signings at the same fixed $d$. We may restrict to a subsequence where (3) for this single target would fail by a fixed positive multiple of $k$ in the logarithm. The entropy lower bound needed there still holds, since

~~~math
      \ln\left(m!\sum_{|V|=m}T_d(V)^r\right)
                           \ge m\ln|I|-O_\lambda(M_I)
~~~

on such a subsequence by Stirling and $m/M_I\to\lambda>0$. The entropy of the ordered word with $\max(2,\lceil r\rceil)$ signings is at least this quantity. For each projection to fewer signings, the signed sum on the sampled block is determined by the prefix and projected suffix by subtracting from the prescribed total. This is the only use of the return equation in that upper bound. The position and direction estimates for the sampled block and the optimization of (9) are unchanged. For integer $r$ take the endpoint of the corresponding interpolation in that proof. Thus the same upper bound holds uniformly even for varying targets. Finally $U_I^r\le |\mathcal L_I|^{r-1}\sum_d T_d^r$ gives (3).

We need the value at two and both derivatives with respect to $r$ there. They are

~~~math
 \begin{aligned}
    G_2(\lambda)&=
        \begin{cases}
           0,&0\le\lambda\le2,
           \\ -\lambda\ln(\lambda/2)+\lambda-2,&\lambda>2 ,
        \end{cases}
    \\ (\partial_-G_2,\partial_+G_2)(\lambda)&=
        \begin{cases}
           (b(\lambda-1)_+,b\lambda/2),&0\le\lambda\le2,
           \\ (\lambda\ln2-1,\lambda\ln2-1),&\lambda>2 .
        \end{cases}
 \end{aligned} \tag{4}
~~~

For example, from the left the maximization after cancellation of the log-two terms is over $x,y\ge0$, $x+y\le1$, with objective $\lambda\ln(x+2^{r-1}y)-x-ry$. At two and $0<\lambda\le2$ the maximizing points have $x+2y=\lambda$. The left derivative is the minimum of $by$ on this segment, namely $b(\lambda-1)_+$. This follows by evaluating at a minimizing point for one bound and taking limits of maximizers from below for the other. For $\lambda>2$ the unique maximum is at $y=1$. The right derivative follows directly from $F_r(\lambda)=r f(\lambda/r)$ above two.

## Combining the blocks

Equivalently draw two valid signings $\sigma,\tau$ on the same set, with weight $(3/4)^{X+Y}$ per ordered pair. Set $z=3/4$. Multiply the total weight by $(H/(2z))^k$ and denote the resulting sum by $Z$. At any fixed counts the contribution is bounded above by the product in (3) at $r=2$ over $L,C,R$ with an extra factor $z^{-m_C}$. Every global pair restricts to local signings in the respective lists. Conversely, pairs of zero-target signings chosen separately on the three intervals concatenate to valid pairs.

For the two outer quarters $G_2$ is maximal throughout $[0,2]$. In the middle the function $G_2(\lambda)+\lambda\ln(4/3)$ has the unique maximum $2/3$ at $8/3$. These optima are jointly feasible. Take even counts $m_L,m_R$ within two of $k/6$ and the remaining $m_C$ in the middle. The lower estimate for zero targets and the upper estimate therefore give

~~~math
                         \ln Z=2M_C/3+o(k).                           \tag{5}
~~~

There are only $(k+1)^2$ choices of the two outer counts. A subsequence of maximizing count triples has convergent ratios $m_I/M_I$. Any fixed violation of the count bounds in (1) incurs a strictly negative gap from the maximum on this compact range. This gives exponential tails.

For a given interval and a fixed local set $V$, requiring $\ln t_I\le u$ for the **first** signing bounds the number of ordered local pairs by

~~~math
     U_I(V)\sum_{d\in\mathcal L_I:\,T_d(V)\le e^u}T_d(V)
              \le |\mathcal L_I| e^{s u}U_I(V)^{2-s},
                     \qquad 0\lt s<1 .
~~~

Requiring $\ln t_I\ge u$ bounds it by $e^{-s u}U_I(V)^{2+s}$. Apply (3) to this block and keep the others at order two. At any limiting count triple attaining (5), the lower threshold in (1) equals $M_I\partial_-G_2(\lambda)-\epsilon k+o(k)$ and the upper one equals $M_I\partial_+G_2(\lambda)+\epsilon k+o(k)$. By (4), taking a sufficiently small fixed $s>0$ gives a strict exponential loss in either estimate. To see uniformity, if the log probability divided by $k$ had limsup zero for a violation, take a maximizing count triple along such a subsequence and pass to limiting ratios. They must attain (5), so the preceding choice of $s$ contradicts the limsup. This proves (1).

## Attaining all the exponents

Choose any $\lambda_L,\lambda_R\in[0,2]$ with $\lambda_L+\lambda_R=8/3$. For each outer interval independently choose

~~~math
               (\lambda_I-1)_+\le y_I\le\lambda_I/2 .
~~~

Then with probability $e^{-o(k)}$ one has simultaneously

~~~math
       m_I=\lambda_I M_I+o(k),\qquad
       \ln t_I=b y_I M_I+o(k),\qquad I=L,R .                         \tag{6}
~~~

More precisely, there are windows with errors $o(k)$ having that probability. In each outer interval use consecutive pieces of relative lengths $y_I$, $\lambda_I-2y_I$, $1-\lambda_I+y_I$, up to rounding. Omit pieces of zero length. For each piece $B$ take even counts within two of $2M_B$, $M_B$, $0$ respectively, using exactly zero in the last case. Allocate the remaining even count to $C$. Its ratio to $M_C$ tends to $8/3$.

On the pieces at density two and on $C$ take arbitrary pairs of valid zero-target signings. On pieces at density one require the two signings to be identical and valid with zero target. The normalized cost at density one still has log $o(k)$ since $G_1(1)=G_2(1)=0$. Thus the concatenated family has total normalized weight $\exp(2M_C/3+o(k))$.

On a density-one piece the sum of $T_0(V)$ over sets with $U_B(V)\ge e^{\delta k}$ is at most $e^{-\delta k}\sum_V U_B(V)^2$. By (3) this discards an exponentially small relative weight for any fixed $\delta>0$. On a density-two piece, $\ln T_0(V)\ge b M_B-\delta k$ and $\ln U_B(V)\le b M_B+\delta k$ except with exponentially small relative weight. Use the same moment bounds at $2-s$ and $2+s$ as above, since the two derivatives at density two equal $b$. For each concatenated signing, the product of the zero-target counts on the pieces in $I$ is a lower bound for $t_I$, and the product of the corresponding $U_B$ is an upper bound by the cut argument. This proves (6) by taking $\delta$ to zero sufficiently slowly. The middle conclusion of (1) holds simultaneously by its exponential tail.

In (6) take $\lambda_L>11/6$ approaching $11/6$, use $y_L=\lambda_L-1$ and $y_R=\lambda_R/2$. The imbalance is strictly above one eighth for each fixed such choice, and both constants in (2) follow in the limit.
