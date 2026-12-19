# A strict local collision bound from one large conjugate

Let $x\in\mathbb F_p^\times$ at an odd prime, $a\to0$ and $M=aN\to\infty$. A return is a signed word $`v\in\{0,1,-1\}^N`$ with $\sum_i v_i x^i=0$. Its weight $|v|$ is its number of occupied sites. Write $z_0=a/2$ and assume

~~~math
             Z=\sum_{v\ {\rm returning}}z_0^{|v|}=e^{o(M)} .
~~~

Suppose there is a nonzero complex number $\beta$ such that for a fixed $0<\theta\le1$,

~~~math
  \big|\ln|\beta|\big|\ge\theta a,\qquad
       \#\left\{\sum_i v_i\beta^i:v\ {\rm returning}\right\}
                                      \le e^{o(M)} .                  \tag{1}
~~~

It suffices that the first bound hold with $\theta-o(1)$ in place of $\theta$. There is no angular condition on $\beta$.

This applies at the [first crossing with small critical value](a-single-weight-at-the-critical-value-or-more-primitive-returns.md) if the lifted unit has a conjugate with this log modulus. Indeed the [projection proof of (5)](finding-the-period-of-a-slow-word-from-its-residue-classes.md#passing-from-every-mask-to-one-unit) applies directly to the modular returns. They belong to the modular kernel and have Euclidean norm at most $\sqrt N$, the same bound used there for differences of binary words. Equal projections have equal readings at the unit, hence at every conjugate. The log count is at most $N\epsilon(a)=o(M)$. For exact lifts the count is just one.

## The resolution and the strict bound

Take any $L\to\infty$ with $L=o(\min(M,\ln(1/a)))$. Partition $[0,N)$ into $m=\lceil M/L\rceil$ consecutive intervals $J_j$ whose lengths differ by at most one. Write $t_j=a|J_j|$, so $t_j\sim L$ uniformly. Put

~~~math
       \varphi(u)=u(1-\ln u)\quad (u>0),\qquad \varphi(0)=0 .
~~~

Fix any $0<u<1$ with $\varphi(u)<\theta$. On each $J_j$ choose $\lfloor(1+u)t_j\rfloor$ sites uniformly and independently between intervals. The mean collision probability $Q$ of two fair binary sums on the resulting mask satisfies, for some $c=c(u,\theta)>0$,

~~~math
       \boxed{\displaystyle
       \ln Q\le -M\left(u+(1+u)\ln\frac{2}{1+u}+c\right).}           \tag{2}
~~~

The corresponding uniform intermediate Fourier profiles in the [local weights theorem](recovering-the-local-weights-of-returns-from-ordinary-binary-collisions.md#the-test) cannot be sharp. For $\theta=1$ this holds at every fixed intermediate level. In particular this case covers the single expanding real conjugate when its log modulus is asymptotic to $a$.

## One free position in separated occupied intervals

For any profile $k_j$ of occupied counts with $\sum_j k_j\le2M$ let $W_{\mathbf k}$ be the total critical weight of returns with this profile. We claim uniformly that

~~~math
       \boxed{\displaystyle
         \ln W_{\mathbf k}\le
            \sum_j t_j\varphi(k_j/t_j)
                       -\theta\sum_{k_j>0}t_j+o(M).}                 \tag{3}
~~~

Without the return restriction the first term is an upper bound by $\binom nk\le(en/k)^k$ and $2z_0=a$. We estimate the return probability for a uniform signed word with the prescribed counts.

Reverse the word and replace $\beta$ by its inverse if necessary, since this multiplies the readings by a fixed scalar. Write $|\beta|=e^{-h}$ with $h\ge(\theta-o(1))a$. Let $\ell=\min_j |J_j|$. Choose integers $b\to\infty$ so slowly that $b=o(m)$ and $bL=o(\ln(1/a))$. Among occupied intervals ignore those with $k_j>|J_j|/2$. Their number is at most $4M/\ell=o(m)$. Greedily select the first eligible interval and skip the next $b-1$ intervals, repeating until none remains. The number $r$ selected satisfies

~~~math
           r\le 1+m/b,\qquad
           bLr\ge\sum_{k_j>0}t_j-o(M).
~~~

In each selected interval distinguish one of the occupied positions uniformly. Freeze all other positions of the word and all signs, including the signs of the distinguished terms. Given these data the unfrozen positions are independent, each uniform over at least $\ell/2$ sites. Fix one possible target at $\beta$ from (1). Expose the distinguished positions in order. For any fixed prefix, consider two choices $i,i'$ at the next interval, ending at site $e$, that both admit completions to that target. Only the later distinguished positions can compensate the difference, and the first of those occurs at least $(b-1)\ell$ sites past $e$. Thus

~~~math
 h e^{-he}|i-i'|
 \le |e^{-hi}-e^{-hi'}|\le|\beta^i-\beta^{i'}|
 \le\frac{2e^{-he-h(b-1)\ell}}{1-e^{-hb\ell}} .
~~~

The last bound sums a geometric series using the spacing between subsequent selected intervals. This uses only moduli, even for complex $\beta$. The conditional fraction of choices permitting a completion is at most

~~~math
 \frac2\ell\left(1+\frac{2e^{-h(b-1)\ell}}{h(1-e^{-hb\ell})}\right)
                     \le \exp\big(-(\theta-o(1))bL\big).
~~~

Indeed $a\ell\sim L$ and $bL=o(\ln(1/a))$. Multiply over the $r$ choices and sum over the targets in (1). The total error in the log is $o(M)$ since $bLr=O(M)$. This proves (3).

## From counts to the collision estimate

Write $g=\theta-\varphi(u)>0$. Choose $0<\epsilon<u/2$ small enough that
$\varphi(u)+\epsilon|\ln u|-\theta(1-\epsilon/u)\le-g/2$. If $\sum_j|k_j-ut_j|\le\epsilon M$, the occupied intervals have total $t_j$ at least $(1-\epsilon/u)M$. The tangent bound for the concave function $\varphi$ at $u$ gives $\sum_j t_j\varphi(k_j/t_j)\le M(\varphi(u)+\epsilon|\ln u|)$. Therefore these profiles have critical mass at most $e^{-gM/2+o(M)}$ each. There are at most $\binom{\lfloor 2M\rfloor+m}{m}=e^{o(M)}$ profiles with total weight at most $2M$.

In the [positive transform (3) and its estimate (4)](recovering-the-local-weights-of-returns-from-ordinary-binary-collisions.md#the-positive-transform-and-the-cost-of-a-wrong-profile), all profiles used have weight at most $2M$. Each transform factor multiplying $W_{\mathbf k}$ is bounded by the exponential in (2) with $c=0$, up to $e^{o(M)}$. Those outside the discrepancy bound have the additional factor $\exp(-(\epsilon M-m)^2/(6M))$ and their total critical mass is at most $Z$. This proves (2), for example with $c=\min(g/4,\epsilon^2/12)$. The exclusion of sharp angular profiles follows by the local weights theorem.

## How many primitive parts can meet an interval?

Take any family of returns of a common weight $k\sim M$ with total critical weight at least $e^{-o(M)}$. A primitive part is a nonempty vanishing subsum with no proper nonempty vanishing subsum, retaining the signs of the word. For a decomposition into disjoint primitive parts $P$, let $r_j$ be the number of parts meeting $J_j$. Define $R_\theta\ge1$ by

~~~math
               \theta R_\theta=1+\ln R_\theta .
~~~

There is a unique such value because $(1+\ln r)/r$ decreases strictly from one to zero for $r\ge1$. For all but a vanishing fraction of the family, uniformly over **all** decompositions,

~~~math
       \sum_j\max_P |P\cap J_j|\ge (1/R_\theta-o(1))M.                \tag{4}
~~~

Here $|P\cap J_j|$ counts occupied sites. Moreover if $\theta=1$, then $r_j=1$ on all but $o(m)$ intervals. Both assertions have exponentially small exceptional fractions for each fixed positive tolerance.

To prove this, we first explain which properties can be imposed on a typical word. Write $l_j$ for its counts. Then

~~~math
 \sum_j|l_j-t_j|=o(M),\qquad
 \theta\sum_{n_j>0}t_j\le\sum_j t_j\varphi(n_j/t_j)+o(M)             \tag{5}
~~~

for the counts $n_j$ of **every** vanishing subsum, including the empty one. For fixed tolerances the first assertion follows from the [occupancy bound](recovering-the-local-weights-of-returns-from-ordinary-binary-collisions.md#what-a-strict-improvement-forces-inside-each-decomposition) over the $2^m=e^{o(M)}$ unions of intervals, using $k\sim M$. For the second, a violation by $\epsilon M$ has total critical weight at most $e^{-\epsilon M+o(M)}$ by (3) and the profile count. Pair the subsum with its complementary return, at cost at most $Z$. Together they determine the original word and their weights multiply. This proves (5) outside exponentially small fractions for fixed tolerances. One can therefore take errors tending to zero, even after passing to any subfamily of relative size $e^{-o(M)}$.

Consider any sequence of words satisfying (5) and any chosen decompositions. Sample an interval $j$ with probability $t_j/M$, and write $r=r_j$ and $l=l_j/t_j$. Then $\mathbb E|l-1|\to0$. Independently keep each whole primitive part with probability $v\in(0,1)$, applying (5) to the chosen union. Its count in the sampled interval is denoted $K$. We have

~~~math
    \theta\,\mathbb E[1-(1-v)^r]\le \mathbb E\varphi(K/t_j)+o(1).
                                                                    \tag{6}
~~~

Conditionally on $j$ with $r>0$, Jensen gives $\mathbb E[\varphi(K/t_j)\mid j]\le\varphi(vl)$. A second upper bound is $vl(1-\ln l+\ln r)$. Indeed $\varphi$ is subadditive on the nonnegative axis, and the sum of $\varphi$ over the $r$ contributions before random selection is at most $r\varphi(l/r)$ by concavity. Both bounds are zero for an empty interval with the continuous convention.

For each fixed $v$ these bounds imply

~~~math
 \mathbb E\varphi(K/t_j)
       \le v\left(1+\mathbb E\ln\min(\max(1,r),1/v)\right)+o(1).
~~~

To see this, on $|l-1|\le\eta<1/2$ replace $l$ by one in the minimum of the two bounds, at cost $O_v(\eta)$ since the logarithm of $r$ is capped at $\ln(1/v)$. Off this event use $\varphi\le1$ and let $\eta$ decrease after taking the limit.

Pass to any subsequential limiting distribution of $r$ on the positive integers with a possible atom at infinity. This is possible by diagonal extraction, and empty intervals have limiting probability zero. Denote the limit by $R$. All functions of $r$ in the last two displays have limits at infinity. Hence

~~~math
     \theta\,\mathbb E[1-(1-v)^R]
                    \le v\left(1+\mathbb E\ln\min(R,1/v)\right).
~~~

Taking $v=1/b$ for integers $b\ge2$ gives $\Pr(R\ge b)\ll_\theta(1+\ln b)/b$, so there is no atom at infinity and $\mathbb E\ln R$ is finite. Divide by $v$ and let $v\downarrow0$. Monotone convergence on the left follows from the finite geometric sum for each value of $R$. We get

~~~math
              \theta\,\mathbb E R\le1+\mathbb E\ln R
                                   \le1+\ln\mathbb E R .
~~~

Thus $\mathbb E R\le R_\theta$. The largest part in each occupied interval has size at least $l_j/r_j$. Summing and using $\mathbb E|l-1|\to0$ gives a limiting lower fraction at least $\mathbb E(1/R)\ge1/R_\theta$. When $\theta=1$ we have $R=1$ almost surely. Since $t_j\sim L$ uniformly, this gives the asserted count of intervals. A failure by fixed tolerance on any fraction $e^{-o(M)}$ would supply a sequence contradicting this argument, by choosing words satisfying (5) and a violating decomposition for each. This proves (4) and the exceptional fraction statements.

The large local parts in (4) may be different from interval to interval. The proof leaves open the regime where every individual absolute log modulus is $o(a)$.
