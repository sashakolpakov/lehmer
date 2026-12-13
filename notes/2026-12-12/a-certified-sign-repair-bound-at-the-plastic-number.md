# A certified sign repair bound at the plastic number

Let $\beta$ be the positive real root of $T^3-T-1$. Let $D_m(E;\beta)$ be the fewest coefficients one must change in a word of $m$ independent fair signs to get a polynomial vanishing at $\beta$. A change can erase the sign or flip it. Then

```math
 d(\beta)=\lim_{m\to\infty}m^{-1}\mathbb E D_m(E;\beta)
 \le 9653/100000 .
```

The limit exists by subadditivity. The fraction on the right is a certified upper bound. It improves the earlier upper bound $2931/15661$ for the infimum over nontorsion units. The computation below checks an inequality over integers and uses no random samples. [Verifier](verify_plastic_sign_repair_bound.py) · [Previous golden-ratio calculation](how-many-coefficients-of-two-random-sign-words-must-change-at-one-prime.md#an-exact-tolerance-that-already-fails-on-half-the-primes)

## A policy with sixteen visible signs

Read coefficients in decreasing order of degree. The carry $s=a+b\beta+c\beta^2$ starts at zero. Choosing digit $y$ sends its three coordinates to $(c+y,a+c,b)$, the coordinates of $\beta s+y$. Keep integer triples in $[-5,5]^3$ that can be reached from zero within the box and can return to zero within the box. There are 179. Every retained state has a path to zero of length at most 13. Padding at zero gives a return of exactly 13 digits from every state. A zero-to-zero path is an exact algebraic relation.

Write $w$ for the next sixteen input signs. A state of the policy consists of a carry $s$ and this forecast $w$. After reading its first sign $e$, the next forecast is its suffix with an independent fair sign appended. Let $w_-,w_+$ denote the two possible new forecasts. For a potential $v$ on this finite state space define

```math
 (Tv)(s,w)=\min_{s\xrightarrow{y}t}\left[
 {\bf1}_{e\ne y}+\frac{v(t,w_-)+v(t,w_+)}2\right].
```

If $Tv\le v+r$ everywhere, choose a minimizing edge. Summing conditional expectations over $n$ steps bounds the expected edits by $nr+\max v-\min v$. The information used to choose the current edge omits the new sign appended at that step, so its conditional law really is fair. For a finite word extend the input by independent auxiliary signs as needed, then use the last 13 output digits for the path to zero. The minimum distance of the actual word is at most the cost of each resulting return, regardless of the auxiliary draws. Taking $m$ to infinity proves $d(\beta)\le r$.

The verifier obtains an integer potential $V$ in units of $1/100000$. From $V=0$ it iterates the displayed update 124 times, rounding the mean of each pair upwards in integer units and subtracting a common entry after each round. It evaluates one further update and checks the maximum increase over all $179\cdot65536$ entries is exactly 9653 units. Rounding upwards ensures that this verifies the required inequality for the exact mean. A direct enumeration of the first-sign choice on a smaller forecast checks the array implementation and the sign order. The final inequality suffices independently of convergence of the iteration. [Exact integer calculation](verify_plastic_sign_repair_bound.py)

## Consequence at large primes

At every fixed $\eta>0.09653$, two independent fair sign words of width $m$ admit native repairs of cost at most $\eta m$ each with probability tending exponentially to one. This follows from the mean bound and bounded differences since the distance changes by at most one upon flipping one input sign. The repairs then work at any common scalar reduction of $\beta$.

The cubic has no rational root and its discriminant is $-23$, so its Galois group on the roots is $S_3$. Four of the six permutations fix a root. Chebotarev's theorem therefore gives a fraction tending to $2/3$ of the primes in $[2^{m-1},2^m)$ with a scalar root. Those with a root of order at most $m^{4/3}$ have total log weight $O_\beta(m^{8/3})$, by summing the logs of the nonzero norms of $\beta^j-1$. This is negligible on the dyadic prime interval. Consequently, in the original two-word, one-prime test, the liminf success probability is at least $2/3$ whenever $\eta>0.09653$. The test requires a common multiplier of order greater than $m^{4/3}$, and it may be chosen before the two inputs are drawn at these primes. [Chebotarev and splitting patterns](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf) · [Order bound](three-ordinary-subset-sums-at-one-random-prime.md#three-estimates-for-the-probability)
