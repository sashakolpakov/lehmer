# A factor of two in four ordinary subset counts

Here is a finite inequality sufficient for uniform exponential growth. It uses four ordinary support sizes at the same multiplier. There is no search for a first collision or for the roots of a generating function.

## The question

For an odd prime $p$, put $n=\lceil\log_2p\rceil$. For $x\in\mathbb F_p^\times$ of order at least $n$ let

~~~math
       A_m=\#\left\{\sum_{i=0}^{m-1}e_i x^i:
                                   e_i\in\{0,1\}\right\}.
~~~

Is there an integer $L\ge2$ such that for **every** sufficiently large $n$, all primes of this bit length and all such $x$, putting $t=\lfloor n/L^2\rfloor$ gives

~~~math
              \boxed{\displaystyle
            A_{L^2t}^{L+2}\, A_t^L
                \ \ge\ 2\, A_{Lt}^{2L+1}\, A_{L^3t}\,?}               \tag{1}
~~~

**Theorem.** This question is equivalent to the existence of $\delta>0$ such that $\ln A_n\ge\delta n$ for all sufficiently large eligible inputs. One can take $L$ to be a power of two. It suffices to test just the bit lengths $n=L^j$, $j\ge2$, allowing a vanishing fraction of exceptional primes at each of these lengths. Under failure of growth, for every fixed $L$ there is a bounded gap between successive exponents $j$ at which a fixed positive fraction of the primes violate (1) for some eligible multiplier.

We may even allow every fixed factor larger than one in place of two, or the factor $1+1/\ln n$ if one only requires violations at infinitely many exponents. Establishing (1) for one $L$ remains open.

## Why the comparison uses four counts

For a sequence of positive counts write $s_m=\ln A_m$ and

~~~math
                D(u)=(L+1)s_{Lu}-L s_u-s_{L^2u}.
~~~

Then the logarithm of the ratio in (1), with the factor two omitted, is

~~~math
      D(Lt)-D(t)
       =(L+2)s_{L^2t}-(2L+1)s_{Lt}+L s_t-s_{L^3t}.                   \tag{2}
~~~

The expression $D(u)$ kills the constant and linear terms of $s_m$. On $\ln m$ it gives the constant $(L-1)\ln L$, so the difference in (2) kills that term too. In particular if

~~~math
                       s_m=m H+b\ln m+O(1)                           \tag{3}
~~~

at all sufficiently large lengths, then $D(u)$ is bounded. Successive differences of this bounded sequence along powers of $L$ cannot stay above $\ln 2$. No convergence of the error in (3) is required.

## Growth implies the inequality

Take $L$ so large that $(L+2)\delta>(3+1/L)\ln2$. Since each new position at most doubles the support,

~~~math
         s_{L^2t}\ge\delta n-L^2\ln2,\qquad
         s_{Lt}\le (n/L)\ln2,\qquad s_{L^3t}\le n\ln2 .
~~~

Using $s_t\ge0$, (2) is then at least a fixed positive multiple of $n$ for all sufficiently large $n$. This proves (1).

## One fixed sequence of counts under failure

Suppose growth fails. By the [binary inverse theorem](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) there are nontorsion algebraic units with arbitrarily small log measure. For the chosen $L$ take one fixed such unit $\beta$ with

~~~math
                     0\lt H=\ln M(\beta)<\min(1/400,\ln2/(2L)).
~~~

In this section use $A_m$ for the numbers of distinct binary sums at $\beta$ in characteristic zero. Let $d$ be its degree and $b$ the number of conjugates on the unit circle. These counts satisfy (3).

Indeed each embedding $\sigma$ bounds absolute values of the sums by a fixed constant times the corresponding radius

~~~math
     R_\sigma(m)=
          \begin{cases}
            |\sigma\beta|^m,&|\sigma\beta|>1,
            \\ m,&|\sigma\beta|=1,
            \\ 1,&|\sigma\beta|<1 .
          \end{cases}
~~~

The product of the radii over all embeddings is $V_m=e^{mH}m^b$. Distinct sums are at least one apart in the maximum embedding norm by integrality of the nonzero difference norm. Packing gives $A_m\ll_\beta V_m$. For the reverse bound, if $b=0$ use the [hyperbolic count (2)](thickness-and-full-density-for-hyperbolic-units.md#statements). If $b>0$ use the [count with a neutral conjugate](../2026-12-19/every-compatible-order-point-and-ideal-class-at-a-fixed-binary-cardinality.md), even at the single count $\lfloor m/2\rfloor$. This proves (3).

Write $D_i=D(L^i)$. By (3), $|D_i|\le C$ for a fixed $C$ at all sufficiently large $i$. Every block of more than $2C/\ln 2$ successive differences $D_{i+1}-D_i$ must therefore contain one strictly below $\ln 2$. For $n=L^{i+2}$ this is exactly a violation of the desired bound in the fixed sequence. For the smaller factor $1+1/\ln n$, use the divergence of $\sum_i\ln(1+1/((i+2)\ln L))$.

## Transfer of all four counts

At every sufficiently large bit length a fixed positive fraction of primes split completely in the normal closure of $\mathbb Q(\beta)$ by the fixed-field prime ideal theorem. Remove the divisors of the norms of $\beta^i-1$ for $1\le i<n$. Their product has log magnitude at most $\sum_{i<n}(d\ln2+iH)=O_\beta(n^2)$, so the loss in proportion tends to zero. Every reduction $x$ at the remaining primes has order at least $n$.

Every difference of two words of length $m\le Ln$ has absolute norm at most

~~~math
                         (Ln)^d e^{LnH}<2^{n-1}\lt p
~~~

for sufficiently large $n$. Thus no nonzero difference disappears in reduction. All four counts in (1) are exactly the fixed counts, since $L^3t\le Ln$. This transfers each violation to the stated proportion of primes.

The sequence $D_i$ used in telescoping is always computed in one fixed number field. At each bit length the four counts transfer together. The primes and multipliers at different lengths need not be related.

## A shorter argument for infinitely many violations

For the equivalence alone one can omit both geometric lower bounds for $A_m$. Take just $0<H<\ln2/(2L)$. Submultiplicativity $A_{u+v}\le A_u A_v$ gives a limit $h=\lim_m s_m/m$. The embedding upper bound gives $h\le H$. To keep the proof elementary we give a separate estimate for the error at this actual rate.

At a cut after $u$ positions, fix a total sum of a word of length $u+v$ at $\beta$. For two representations by a prefix sum and a suffix sum, the difference of the suffix sums belongs to $\mathbb Z[\beta]$. In the contracting and neutral embeddings it has modulus at most $v$. In the expanding embeddings it equals the difference of the prefix sums divided by $\beta^u$ up to sign and has modulus at most $u$. Thus there are at most $(1+2(u+v))^d$ possible suffix sums by packing about any one of them. Each determines the prefix sum. Taking $u=v=m$ gives

~~~math
                2s_m-d\ln(1+4m)\le s_{2m}\le2s_m .
~~~

Divide by $2m$ and sum along successive doublings. Then $0\le s_m-mh\ll_d\ln(2m)$. Put $e_i=s_{L^i}-L^i h$, so $e_i=O_{\beta,L}(i+1)$. The exact identity

~~~math
               \sum_{i=0}^{j-1}D_i=L(e_j-e_0)-(e_{j+1}-e_1)
~~~

shows that the partial sums of $D_i$ are $O_{\beta,L}(j+1)$. If $D_{i+1}-D_i$ were eventually at least $\ln2$, the partial sums would grow at least quadratically. Even eventual increase by any prescribed positive sequence with divergent sum would force $D_i\to+\infty$ and contradict this linear bound. This proves infinitely many violations using only packing and the transfer argument once the unit is given.

## A version with no numerical margin

One may drop the factor two and delete a **single position** in the central count. The open test becomes

~~~math
             \boxed{\displaystyle
             A_{L^2t-1}^{L+2} A_t^L
                      \ \ge\ A_{Lt}^{2L+1} A_{L^3t}.}                 \tag{4}
~~~

The same equivalence and bounded-gap statement hold. Growth pays for the deletion since its log cost is at most $(L+2)\ln2$. In the other direction there is a positive cost for the fixed unit at every length, even if the cost varies with the unit.

Indeed fix a conjugate of modulus $\rho>1$ and an integer $q>1/(\rho-1)$. The set $E$ of sums through the first $m$ positions is disjoint from $E+q\beta^m$. In this embedding any difference of two sums has modulus at most $(\rho^m-1)/(\rho-1)<q\rho^m$. The triangle inequality for symmetric differences along the $q$ successive translates gives

~~~math
              2|E|\le q\,|E\mathbin{\triangle}(E+\beta^m)|,
                   \qquad A_{m+1}\ge(1+1/q)A_m .
~~~

Thus (4) at $t=L^i$ requires $D_{i+1}-D_i\ge(L+2)\ln(1+1/q)>0$ for the fixed unit. The preceding arguments apply with that constant. The norm comparison also transfers the shortened count.

Consequently any $L$ passing (1) or (4) would give the explicit bound $\ln M(\beta)\ge(\ln2)/L$ for every nontorsion unit. To see this, in the shorter argument take $0<H<(\ln2)/L$. Then $(Ln)^d e^{LnH}<2^{n-1}$ still holds for large $n$, and the packing argument needs no smaller cutoff.
