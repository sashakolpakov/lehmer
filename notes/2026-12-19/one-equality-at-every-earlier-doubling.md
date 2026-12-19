# One equality at every earlier doubling

At a retained index $h$ with width $n=2^h$, ask for **one pair** $U,V$ satisfying

~~~math
            U(x_i)=nV(x_i)\pmod {p_i}
                  \qquad\text{at every retained }i\le h .
~~~

Require a nonzero value at $h$. With the digit bound below, the first width of such a pair is within absolute factors of the [first width for signed digits at the last index alone](the-first-signed-ratio-equal-to-the-width.md#the-finite-test), both capped at $n$. The same comparison holds if one prescribes different ratios and even requires zero at some earlier indices and nonvanishing at all the others, using higher precision at small primes.

The [simultaneous signed count](simultaneous-signed-ratios-at-the-first-doublings.md) keeps digits in $`\{-1,0,1\}`$ under a small total rate condition on a recent list. Here the list includes the entire history. The digit bound is below $n^{0.47}$ eventually, and $n^{o(1)}$ if uniform exponential growth fails.

## The data

Use the [first doubling selection](a-binary-count-at-the-first-doubling-of-the-relation-length.md#finite-test) starting at a sufficiently large fixed index. Thus $n_i=2^i$, $p_i$ has $n_i^2$ bits and $x_i$ has order at least $n_i^2$. Write $Y_m(x)$ for the number of subset sums of the first $m$ powers starting at one. With $d_i$ the selected relation length put

~~~math
      t_i=2\ln(2n_i),\qquad f_i=\frac{\ln Y_{n_i}(x_i)+t_i d_i}{n_i},
            \qquad u_i=\frac{t_i d_i}{n_i f_i}.
~~~

Take any sufficiently large retained $h\in K$ and put $K_h=K\cap[1,h]$, $W=nh^8$ and $\Lambda=h^3\ln 2$. The basic list is $`A=\{(i,1):i\in K_h\}`$. For the option of extra powers below, write $\ell=(i,v)$ for a member of the list. Set

~~~math
  D=\sum_{\ell=(i,v)\in A}d_i,\qquad
  \zeta=\sum_{\ell=(i,v)\in A}v f_i,\qquad
  Q=128(10h+10)\left\lceil\exp(15\zeta/8)\right\rceil .                \tag{1}
~~~

A word of width $b$ is an integer polynomial of degree below $b$ with all coefficient magnitudes strictly below $Q$, including the zero polynomial. Thus its evaluation is a sum of $Q-1$ differences of binary readings. For the basic list $D<2d_h$ by successive doubling, and $\zeta\le h(\ln 2)/4$ since $f_i<0.17$. The [exact minimizing lift](a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact) is a nontorsion algebraic unit $\alpha_i$ of degree $d_i$ with log Mahler measure $H_i<0.4$. Write $P_i$ for its minimal polynomial.

We allow adjoining distinct pairs $(i,v)$ with $i\in K_h$, $2\le v\le h$, provided $\alpha_i^v$ has degree $d_i$ and

~~~math
                D\le4d_h,\qquad \zeta\le h(\ln 2)/4 .                 \tag{2}
~~~

These rules give $\ln Q\le (15/32)\ln n+O(\ln h)$. The ceiling in (1) and test (2) use only integer powers and integer root comparisons since $\exp(n\zeta)$ is an integer. The degree check is linear independence of the first $d_i$ powers of $T^v$ in $\mathbb Q[T]/(P_i)$.

## Finite precision at all earlier indices

The monic polynomial $P_i$ is determined by $p_i,x_i,d_i$. Among monic integer polynomials of degree $d_i$ with coefficient one-norm at most $2^{d_i+1}$ it is the unique one vanishing at $x_i$ modulo $p_i$. Indeed $P_i$ qualifies by the root factorization. For any other candidate $R$, the positive absolute norm of $R(\alpha_i)$ is divisible by $p_i$, yet its logarithm is at most

~~~math
          d_i(d_i+1)\ln 2+d_i H_i=o(n_i^2)
~~~

since $d_i\ll n_i/i$. Also $`\ln|\mathop{\mathrm{disc}}P_i|\le d_i\ln d_i+2(d_i-1)H_i=O(n_i)`$ by Hadamard on the Vandermonde matrix. Thus the chosen root is simple modulo $p_i$.

Use the precision and coordinate

~~~math
       r_{i,h}=\left\lceil nh^{12}/n_i^2\right\rceil,\qquad
       z_\ell=X_{i,h}^v\bmod p_i^{r_{i,h}},
~~~

where $X_{i,h}$ is the unique root of $P_i$ lifting $x_i$ to this modulus. Each successive digit is obtained by a linear congruence with invertible coefficient $P_i'(x_i)$. In particular $r_{i,h}=1$ for $i\ge h/2+6\log_2 h$, including $h$.

Prescribe coprime nonzero integers $a_\ell,e_\ell$ with $e_\ell>0$ and

~~~math
        M_\ell=\max(|a_\ell|,e_\ell),\qquad d_i\ln M_\ell\le d_h\Lambda .
~~~

For $B\subseteq A$ let $C_B(b)$ consist of distinct vectors given by a single pair of words of width $b$ satisfying

~~~math
        y_\ell=e_\ell U(z_\ell)=a_\ell V(z_\ell)
                  \pmod {p_i^{r_{i,h}}},\qquad
        y_\ell=0\quad(\ell\in B).                                     \tag{3}
~~~

The cleared equation is used even if a scalar is a nonunit. Every equality descends to the original prime. Nonvanishing at higher precision need not descend to the first digit.

Put $g_\ell=vH_i$ and $\sigma=\sum_{\ell\in A}g_\ell$. By [the binary lower bound (6)](the-first-signed-ratio-equal-to-the-width.md#lifting-and-a-norm-bound-for-a-short-reading), $H_i\le (50/27) f_i$. Thus $\sigma\le 15\zeta/8=O(h)$. All tests (3) through $W$ are exact at the algebraic units $\alpha_i^v$, including equality of two output vectors. Indeed for a polynomial of width $b\le W$ with coefficient magnitudes at most $4M_\ell Q$, the log absolute norm of any nonzero reading in the field of $\alpha_i$ is at most

~~~math
     d_i\ln(4bQ)+d_h\Lambda+b g_\ell
           =O(nh^9)\lt r_{i,h}\ln p_i .
~~~

Vanishing at the lifted residue would imply divisibility of the norm by $p_i^{r_{i,h}}$. For example, on the order $\mathbb Z[\alpha_i]$ evaluation at $X_{i,h}$ surjects onto the residue ring. Its kernel would contain the principal ideal of the reading, whose index is its absolute norm. The reverse transfer follows by reduction.

One can also use prime fields throughout by replacing each coordinate of precision greater than one by a reducing root of $P_i$ at a prime of $n^2$ bits and then taking its $v$-th power. Such a root of order at least $n^2$ before powering exists by the [uniform prime estimate](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence), since $d_i\ln(n^2)=o(n^2)$ and $H_i<0.4$. The same norm bound is below its log prime. All the counts and nonzero tests are unchanged.

## The simultaneous count

Set

~~~math
       m_\ell=b g_\ell-d_i\ln M_\ell,\qquad
       L_B=\sum_{\ell\notin B}(m_\ell)_+,\qquad E=D\ln(5bQ).
~~~

For $1\le b\le W$ we have

~~~math
               L_B-2E\le\ln|C_B(b)|\le L_B+E .                       \tag{4}
~~~

A coordinate with $m_\ell<-d_i\ln(bQ)$ must vanish. For any nonempty $P\subseteq A\setminus B$ with

~~~math
             \min_{\ell\in P}m_\ell\ge3E+\ln(2|P|),                   \tag{5}
~~~

the lower bound in (4) holds with additional loss $\ln 2$ even when all coordinates in $P$ must be nonzero.

To prove this, first consider joint readings at the units with digits $0,\ldots,Q-1$. Their log count is at least $b\sigma$. Indeed the minimal polynomials of $\alpha_i^v$ are distinct by degree at different retained indices and by log measure $vH_i$ at the same index. Every joint relation is divisible by their product of log measure $\sigma$. In any rank-$`k`$ lattice of these relations take an integral basis with strictly increasing leading degrees by integer row operations. Each Gram-Schmidt residual is still divisible over the reals by the product, with the same nonzero integral leading coefficient as the corresponding row. Jensen's formula and Parseval therefore bound its Euclidean norm below by $\exp(\sigma)$. This gives covolume at least $\exp(k\sigma)$. Apply the [logarithmic digit theorem (1)](a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md) with $t=\exp(\sigma)$, using $Q\ge128t\ln(8W)$.

We give the remaining packing argument to account for the increased alphabet. At a coordinate $\ell$, algebraic integers in the field with all embedding moduli bounded by $R\max(1,|\tau(\alpha_i^v)|)^{b-1}$ number at most

~~~math
               (1+2R\exp((b-1)g_\ell/d_i))^{d_i}.
~~~

Scale away the factors following $R$. The integral norm of a nonzero difference gives separation at least $\exp(-(b-1)g_\ell/d_i)$ in maximum modulus. Pack balls of half this radius in the real embedding space with one complex plane per conjugate pair.

At a solution write $U(\alpha_i^v)=a_\ell w$ and $V(\alpha_i^v)=e_\ell w$ for an algebraic integer $w$ by Bézout. Use $R=bQ/M_\ell$ for $w$. The log count at this coordinate is at most $(m_\ell)_++d_i\ln(3bQ)$. The norm bound on $w$ gives the forced zero assertion. This proves the upper bound of (4).

For the lower bound let $`J=\{\ell\notin B:m_\ell>0\}`$ and $D_J=\sum_{\ell=(i,v)\in J}d_i$. Among the distinct joint readings with digits $0,\ldots,Q-1$, fix the coordinates outside $J$ to give a largest fiber $\mathcal U$. Packing there with $R=bQ$ gives

~~~math
       \ln|\mathcal U|\ge b\sum_{\ell\in J}g_\ell-(D-D_J)\ln(3bQ).
~~~

On $\mathcal U^2$ use the map

~~~math
      (u,v)\longmapsto(e_\ell u_\ell-a_\ell v_\ell)_{\ell\in J}.
~~~

Packing with $R=2bQM_\ell$ bounds the log size of its image by

~~~math
             \sum_{\ell=(i,v)\in J}(b g_\ell+d_i\ln M_\ell)
                          +D_J\ln(5bQ).
~~~

A largest fiber has log size at least $L_B-2E$. Subtract a fixed pair of representatives in that fiber from every pair of representatives there. The two resulting words satisfy (3), with both readings zero outside $J$. The vectors obtained are distinct since the native outputs recover both differences by division in the fields, and transfer preserves distinctions. This proves (4). The upper bounds for $`C_{B\cup\{\ell\}}(b)`$ summed over $\ell\in P$ cost at most half of the lower count under (5), as required.

## The first width for the scalar n

Require $(h,1)\notin B$, $M_{(h,1)}=n$ and all $M_\ell\le n$. Let $s_h$ be the first width with a vector in (3) nonzero on all of $A\setminus B$, using $n$ if none exists through $n$. Then

~~~math
               \boxed{\displaystyle c u_h\le s_h/n\le C u_h}         \tag{6}
~~~

for absolute positive constants, uniformly at ties. The same bounds hold with **only the original prime congruences** at all coordinates if nonvanishing is required at $(h,1)$ and optionally at any other coordinates with $r_{i,h}=1$. One can also require both words to vanish individually on $B$. Indeed the lower bound uses only the last prime and the upper construction vanishes individually on $B$.

For the upper bound suppose $u_h\le1/3$. Using any earlier unit as a trial at $h$ gives by the [native score and volume estimates (1) and (2)](a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact)

~~~math
             H_i\ge f_h-\frac{3t_h d_i}{2n}\ge f_h/2
                        \qquad(i\in K_h).
~~~

Thus (5) holds at $b=\lceil C_1 h d_h/f_h\rceil$ if $b\le n$ for a sufficiently large absolute $C_1$, since $D\le4d_h$, $\ln(5nQ)=O(h)$ and $|A|\le h^2$. If $b>n$ the cap suffices, as it does for $u_h>1/3$.

For the lower bound consider an actual success at width $b\le n$. Write $d=d_h$. One of the two word values $Z$ at $\alpha_h$ is a nonzero multiple of $n$ in the order by coprimality. Apply the [short norm bound (7)](the-first-signed-ratio-equal-to-the-width.md#lifting-and-a-norm-bound-for-a-short-reading) to its polynomial scaled by $1/Q$. The proof by the multiplication matrix is homogeneous over real scalars, giving

~~~math
  d\ln n\le\ln|N(Z)|\le
       d\ln Q+\frac d2\ln(2nb/d)+4bH_h+\frac{2b}{n}d\ln(2n).
~~~

If $b\ge d h^4$ then $u_h\ll b/n$ directly from $f_h\gg h^{-3}$. Otherwise the two terms after $d\ln Q$ involving $H_h$ and $d\ln(2n)/n$ cost $O(b f_h)$ together. Hence

~~~math
              \tfrac1{32} d\ln n\le O(d\ln h)+O(b f_h).
~~~

Absorption proves the lower bound. The cap alone satisfies it when no prefix succeeds.

By the [first doubling theorem](a-binary-count-at-the-first-doubling-of-the-relation-length.md#finite-test), uniform exponential growth at the original prime bit length is therefore equivalent to $\sum_{h\in K}s_h/2^h<\infty$. This holds also for the least or greatest capped first width over the permitted choices, by uniformity. The convergence remains open.

### Alphabet and heights under failure

If uniform growth fails, $f_i\to0$ independently of ties. For the basic list $\zeta=o(h)$ by Cesàro, so $Q=n^{o(1)}$. The same holds for any enlarged lists with $\zeta=o(h)$. For these lists the comparison (6) then holds with any fixed $1/2<\gamma\le B_0$ when $M_{(h,1)}\ge n^\gamma$ and every $M_\ell\le n^{B_0}$. Indeed the coefficient $1/32$ in the lower argument becomes $\gamma-1/2-o(1)$, and the upper constant may depend on $B_0$.

To include growing families of powers in that case, let $l_i$ be the number of retained indices strictly after $i$ through $h$. Choose any integer $R_h\to\infty$ slowly enough that $R_h\le h$ and $R_h^2\sum_{i\in K_h}f_i=o(h)$. Take every degree-preserving $v\le\min(R_h,2^{l_i/2})$ at $i$. All powers preserve degree at sufficiently late indices by the [class product argument](disjoint-powers-and-a-joint-count-at-all-the-retained-widths.md#every-power-preserves-degree). We have $D\le d_h\sum_{l\ge0}2^{-l/2}<4d_h$ and $\zeta=o(h)$ as claimed.

## A transition at larger height

Assume $f_h\le(\ln 2)/500$, $(h,1)\notin B$ and $M_{(h,1)}=2^{h^3}$. Allow the entire height range $d_i\ln M_\ell\le d_h\Lambda$ elsewhere. Let $`s_h^*`$ denote the first success with the same nonzero requirements as in (6), now capped at $W$. The test succeeds and

~~~math
 \boxed{\displaystyle
   \frac{d_h}{H_h}\big(\Lambda-\ln(WQ)\big)
       \le s_h^*\le
   \left\lceil\frac{d_h}{H_h}\big(\Lambda+16\ln(5WQ)\big)\right\rceil .} \tag{7}
~~~

Indeed $H_h\le (50/27)f_h<1/100$ so [the small-measure support bound](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) gives $f_h\ge H_h+t_hd_h/n$. Testing any earlier retained unit at $h$ now gives $H_i\ge H_h+t_h d_h/(4n)$ because $d_i\le d_h/2$. Thus every $g_\ell\ge H_h$. The upper endpoint is below $W$ by [the degree bound](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs), $H_h\gg(\ln h/h)^3$. At that endpoint (5) holds since $D\le4d_h$. Below the lower endpoint even the last coordinate is forced to vanish. The proof again works for the original prime version of (6).

As $\ln(WQ)=O(h)$ this gives relative error $O(h^{-2})$ around $d_h\Lambda/H_h$. Thus the [product comparison](simultaneous-signed-ratios-at-the-first-doublings.md#a-product-over-retained-indices) continues to hold with these first widths including all earlier doublings.
