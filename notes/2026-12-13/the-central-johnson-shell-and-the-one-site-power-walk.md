# The central Johnson shell and the one-site power walk

Let $n=4m$ and $w_i=x^i$ for $0\le i<n$ in $\mathbb F_p$. Give the sites a uniformly permuted list of $m$ plus signs, $m$ minus signs and $2m$ zeros. Write $D(y)$ for the probability that the signed sum is $y$, and put

```math
 B(t)=\sum_y D(y)e_p(ty),\qquad \Phi(t)=\frac1n\sum_{i\lt n}e_p(tw_i),
 \qquad V(t)=n(1-|\Phi(t)|^2),
```

where $e_p(u)=\exp(2\pi i u/p)$. The symmetry between the signs makes $B(t)$ real. For the single central shell of the Johnson layer one has, at every frequency,

```math
 |B(t)|\le e^{-nV(t)/(16(n-1))},\qquad
 B(t)\ge -1/(n-2).
```

As $V(t)\to0$ one has $1-B(t)=nV(t)/(4(n-1))+O(V(t)^2)$ with an absolute implied constant. Thus the one-site walk detects the full near-unit spectrum of this shell at relative scale $1/n$. Both inequalities and the expansion apply to arbitrary lists of residues. [The central shell and the weighted prime problem](one-central-johnson-shell-on-the-original-prime-power-list.md)

## Averaging all pairings

Fix any perfect matching of the sites. Reveal the unordered labels on its pairs. Conditional on this information, the orientations in pairs with distinct labels are independent and fair. A pair with one zero contributes a factor of modulus $c_{ij}=|\cos(\pi t(w_i-w_j)/p)|$ to the conditional characteristic function. Bound every other factor by one. The set of zero sites is a uniform half-set, giving

```math
 |B(t)|\le
 \frac{[z^{n/2}]\prod_{ij}(1+2c_{ij}z+z^2)}{\binom n{n/2}}
 \le \prod_{ij}\frac{1+\max(c_{ij},1/2)}2 .
```

For the second inequality first raise each $c_{ij}$ to $d_{ij}=\max(c_{ij},1/2)$. After normalizing each factor at one, it is a symmetric unimodal probability on $0,1,2$. Replacing a fair binomial pair by this law decreases the central mass of the total sum. Indeed the replacement moves mass from the center to the two neighbors, and the other factors have a symmetric unimodal convolution. The latter fact follows by writing each such law as a mixture of uniforms on centered intervals. Undoing the normalizations proves the inequality.

Put $Z_i=e_p(tw_i)$. Each product factor is at most $\exp[-(1-\Re(Z_i\overline Z_j))/8]$, since $1-\max(|\cos u|,1/2)\ge(1-\cos(2u))/4$. Average the logarithmic bounds over all perfect matchings. Each pair occurs in a fraction $1/(n-1)$ of them and $\sum_{i<j}(1-\Re(Z_i\overline Z_j))=(n^2-|\sum_i Z_i|^2)/2$. This proves the exponential bound.

Consequently, with $s=\lfloor n/32\rfloor$ and $n\ge32$,

```math
 \max_y D(y)\le e^{-n/32}+\frac1p\sum_t|\Phi(t)|^{2s}.
```

Indeed for $z=|\Phi(t)|^2\le1/2$ the exponential bound is at most $e^{-n/32}$. On $1/2\le z\le1$ use $-\ln z\le2(1-z)$. The positive moment is the probability that two independent walks of $s$ steps, sampling single sites with replacement, have the same sum. An exponential upper bound on this positive moment at the prescribed prime width would suffice for the uniform central-shell bound.

## The leading term near a unit eigenvalue

Choose principal angles $\theta_i$ for the $Z_i$ relative to the argument of their mean, choosing an arbitrary center if the mean vanishes. Let $E=\sum_i(\theta_i-\bar\theta)^2$. Then $E\le(\pi^2/2)n(1-|\Phi(t)|)$ by $\theta^2\le(\pi^2/2)(1-\cos\theta)$ for $|\theta|\le\pi$. For the permuted labels $\epsilon_i$ set $X=\sum_i\epsilon_i\theta_i$. Exchangeability and $\sum\epsilon_i=0$ give $\mathbb E X^2=nE/(2(n-1))$. In particular $1-B(t)\le (\pi^2/8)n^2(1-|\Phi(t)|)/(n-1)$.

One can generate the signs by choosing the nonzero support, pairing it uniformly and independently orienting each pair with opposite signs. Given the pairing, $X$ is a sum of independent signs times the angle differences. Its fourth moment is at most three times the squared sum of the squared differences, hence at most $12E^2$. The conditional law gives the same bound after averaging. Also $V(t)=E+O(E^2)$ by expanding $1-\cos(\theta_i-\theta_j)$ and summing over pairs, using $\sum_{i<j}(\theta_i-\theta_j)^2=nE$ and $\max_{ij}(\theta_i-\theta_j)^2\le2E$. Taylor's theorem for $\mathbb E\cos X$ gives the stated expansion. The exponential upper bound forces $V(t)\to0$ whenever $|B(t)|\to1$.

## The exact negative Johnson eigenvalue

Let $K$ choose uniformly a half-set $A'$ meeting the current half-set $A$ in $m$ sites. The difference between $A$ and $A'$ has exactly the law defining $D$. On the uniform Johnson layer, $B(t)=\langle f_t,Kf_t\rangle$ for $f_t(A)=e_p(t\sum_{i\in A}w_i)$. The least eigenvalue of $K$ is $-1/(n-2)$, and every nonconstant eigenvalue has absolute value at most $1/(n-2)$. Hence

```math
 \left|B(t)-|\mathbb E_A f_t(A)|^2\right|
 \le\frac{1-|\mathbb E_A f_t(A)|^2}{n-2}.
```

Here is a direct calculation. Let $U_j$ span inclusion indicators of sets of size $j$. These spaces are nested. For a $j$-set $T$, the conditional probability that $T\subset A'$ is a function of $|A\cap T|$. Its binomial expansion in that argument shows that $K$ acts by a scalar on $U_j/U_{j-1}$, since the highest term is the indicator of $T\subset A$ and every lower term lies in $U_{j-1}$. Self-adjointness gives the same scalar on the orthogonal difference. The product of $j$ differences of site indicators for disjoint pairs belongs to this difference, since any monomial of degree less than $j$ misses an entire pair and its swap reverses the product. Evaluate at an $A$ containing exactly the first member of each pair. For background on these eigenspaces, see [Filmus, *An orthogonal basis for functions over a slice of the Boolean hypercube*](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v23i1p23).

The indicators in $A'$ on $A$ and on its complement come from two independent uniform half-sets of size $m$ in $2m$ positions. For a balanced sign string on $2m$ positions, the expectation of a product on $2h$ positions is $(-1)^h a_h$, where $a_h=\binom m h/\binom{2m}{2h}$ by the coefficients of $(1-z^2)^m$. Odd products average to zero. Expanding the product of indicator differences gives zero for odd $j$, and for $j=2l>0$ the eigenvalue is

```math
 \lambda_{2l}=\frac{(-1)^l}{4^l}\sum_{h=0}^l\binom{2l}{2h}a_h a_{l-h}.
```

For $1\le h<m$, one has $a_h\le1/(2m-1)$ by consecutive ratios. If $1\le l<m$, every product has such a factor, and the even binomial terms sum to $4^l/2$. Equality in the absolute bound holds at $j=2$. When $l=m$ the two balanced strings must be opposite on every site for the indicator product to survive, so the eigenvalue is $(-1)^m/\binom{2m}m$, again within the bound, including $m=1$.

## The return can move in either direction

Compare $D(0)$ with the collision of two independent uniform half-sets, $I=\sum_y\Pr[s(A)=y]^2$. Genuine inputs of the same original prime width give strict inequalities in both directions.

| $x$ | $p$ | $D(0)$ | $I$ |
|---|---|---:|---:|
| $2^{86}+17$ | $x^3-x-1$ | $12/420$ | $154/4900$ |
| $2^{86}+32$ | $x^3+x^2+1$ | $18/420$ | $190/4900$ |

Both values of $p$ are prime, $\lceil\log_2p\rceil=259$, and every one of the first 258 positive powers differs from one. Thus the original width is eight in both cases. The counts and arithmetic can be checked in PARI/GP.

```gp
test(x,p) = {
  my(v=vector(8,i,Mod(x,p)^(i-1)), tw=List(), fo=List());
  for(i=1,8, for(j=i+1,8, listput(tw,v[i]+v[j]);
    for(k=j+1,8, for(l=k+1,8, listput(fo,v[i]+v[j]+v[k]+v[l])))));
  print(isprime(p)," ",logint(p,2)+1," ",prod(i=1,258,Mod(x,p)^i!=1),
    " ",sum(i=1,#tw,sum(j=1,#tw,(i!=j)&&(tw[i]==tw[j]))),
    " ",sum(i=1,#fo,sum(j=1,#fo,fo[i]==fo[j])));
};
x=2^86+17; test(x,x^3-x-1)
x=2^86+32; test(x,x^3+x^2+1)
```

Distinct singletons ensure that two unequal two-subsets with equal sums are disjoint, as the central-shell count requires. Reflection on the layer bounds the spectral error, yet its sign at the zero target can change between eligible inputs.
