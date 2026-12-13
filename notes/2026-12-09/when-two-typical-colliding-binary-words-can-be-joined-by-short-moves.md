# When two typical colliding binary words can be joined by short moves

Take independent fair words on $n$ prescribed sites and an endpoint map into a finite or countable set. Conditional on equal endpoints, each individual fiber carries uniform independent words. Join vertices of a fiber by an edge if their Hamming distance is at most $s$. If the unconditional probability of equal endpoints is $e^{-E}$, then
$$
 \Pr(\text{the pair lies in different components}\mid\text{equal endpoints})
 \le 2\exp\!\left(E-\frac{(s+1)^2}{2n}\right).                              \tag{1}
$$
This works for each mask of an original prime-field binary word, using the mask size and its own collision entropy. Thus any quantity preserved by every weight-at-most-$s$ modular return is preserved by a typical full return when $(s+1)^2/(2n)-E\to\infty$. For a common integral polynomial divisor of the short signed differences this conclusion applies to the complete remainder, including multiplicities. It uses only the announced short divisibilities.

There are also actual high-order prime multipliers at which typical colliding words lie in different components even though the bounded-weight moves incident to their first tape already have the exact full relation polynomial as their Laurent gcd. For each fixed Salem number $1<\beta<\sqrt2$ there exist $c_\beta>0$ and a positive proportion of primes in every sufficiently large dyad with such marks at their natural width $n=\lceil\log_2 p\rceil$. At these marks
$$
 \frac{\ln|S_n(x)|}{n}=\ln\beta+o_\beta(1),\qquad
 s=\left\lfloor\frac{c_\beta\ln n}{\ln\ln n}\right\rfloor .                 \tag{2}
$$
Here $S_n$ is the actual support of the binary sum, and the two assertions about the sampled collision hold jointly with conditional probability tending to one. The examples have a growing radical degree. If Salem numbers approach one, a diagonal choice gives support exponent tending to zero as well. The scale between (1) and (2) remains open.

## Separation inside the fair cube

Use ambient cube probability $\mu$. If $A,B$ have mutual Hamming distance at least $t$, put $f=\operatorname{dist}(\cdot,A)$ and $a=\mathbb Ef$, omitting empty sets. Changing one input bit changes $f$ by at most one. The bounded-differences inequality gives
$$
 \mu(A)\le e^{-2a^2/n},\qquad \mu(B)\le e^{-2(t-a)_+^2/n},
 \qquad \mu(A)\mu(B)\le e^{-t^2/n}.
$$
For the second bound use one when $a>t$. The bounded-differences estimate here follows by successive conditioning on the bits and the exponential moment bound $e^{\lambda^2/8}$ for a centered variable whose range has length one.

For a fixed fiber of mass $u$, let its component masses be $u_i$. Assign each component independently to one of two colors with equal probabilities. The two unions are separated by at least $s+1$, so taking the expectation of the product of their masses gives
$$
 u^2-\sum_i u_i^2\le 4e^{-(s+1)^2/n}.
$$
The same difference is at most $u^2$. Summing over the fibers, use $\min(u^2,b^2)\le ub$ and $\sum u=1$. This bounds the unconditional probability of equal endpoints in distinct components by $2e^{-(s+1)^2/(2n)}$. Division by $e^{-E}$ proves (1). For a fixed fiber of cube mass $u$, the corresponding conditional failure probability is at most $4e^{-(s+1)^2/n}/u^2$. [Previous short-neighbor and clique bounds within the actual collision law](sparse-returns-at-one-word-in-a-prescribed-binary-fiber.md)

## A fiber with an isolated tape at a Salem number

Let $d=\deg\beta$, $H=\ln\beta$ and $P$ be the minimal polynomial of $\beta$. At length $k$ take the tape with ones only at $0,k-1$. Any other binary representation on the same sites of $1+\beta^{k-1}$ must omit both extreme sites: a single power cannot be a sum of other distinct positive powers. Indeed any larger exponent is excluded at the expanding real place, and any smaller one at the inverse real place.

When $k$ is sufficiently large, such another representation exists on the interior sites $1,\ldots,k-2$. At both real places the target divided by the corresponding extreme power of that interior interval is $\beta+\beta^{-(k-2)}$, which tends to the interior value $\beta<1/(1-\beta^{-1})$. The neutral coordinates of $1+\beta^{k-1}$ stay bounded. The fixed-source two-wing completion theorem therefore supplies an actual interior binary representation. [Native interior at both real places](exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md#reaching-the-midpoint-in-both-real-places)

The difference between the two representations is primitive in the following sense: it contains no proper nonempty zero subsum with the original signs. Each sign-preserving zero summand needs at least two positive terms by uniqueness of singleton representations, and the full difference has only two. If a primitive signed relation has weight $w\ge2$, every gap between successive occupied indices is at most $d\ln w/H$. For a gap $b-a$ write the relation as a lower cluster of top degree $a$ plus $T^b U(T)$. Primitivity gives $U(\beta)\ne0$. At all $d-1$ other conjugates $|U|\le w$, since their moduli are at most one. Its nonzero integral norm implies $|U(\beta)|\ge w^{-(d-1)}$, while the lower cluster has modulus at most $w\beta^a$. This proves the gap bound. It follows that our tape is isolated among moves of Hamming size $s$ whenever
$$
                 (s-1)d\ln s < (k-1)H.                                    \tag{3}
$$

## The original high-order prime marks and the conditional pair

In a prime dyad $(X,2X]$ write $n_0=\lceil\log_2 X\rceil$, fix $a=1/4$, and take a prime $m\sim n_0/(a\ln n_0)$. For example use the largest prime up to the right side. The prime number theorem gives the asymptotic. All sufficiently large prime $m$ give irreducible $P(T^m)$ by Capelli's criterion: if $\beta$ is an $m$th power in $\mathbf Q(\beta)$ its root is another unit of that field, and the fixed nonzero class of $\beta$ in the free part of the unit group is divisible by only finitely many primes. The powers $1,\alpha,\ldots,\alpha^{m-1}$ for $\alpha^m=\beta$ are independent over $\mathbf Q(\beta)$. The $m$ lanes of index classes modulo $m$ have lengths $k=\lfloor n/m\rfloor$ or $k+1$, with $k\sim a\ln n$ throughout the dyad.

A positive fraction of the dyad has a degree-one reduction of $\beta$ of order $>\sqrt p$. Removing $p\equiv1\bmod m$ costs a relative $O(1/m)$ by Brun–Titchmarsh, and the selected reduction then has a unique $m$th root $x$ in $\mathbf F_p$, of the same order. All binary equalities for this $x$ are exactly its native equalities outside a further negligible fraction of primes. Here is the uniform count. At $\beta$, the number of signed values of a $j$-site word is at most $C_\beta e^{jH}(1+j)^{d-2}$ by the conjugate-coordinate box. Thus the number of native signed values of a full word at $\alpha$ is at most $\exp(nH+O_\beta(n\ln(2k)/k))$. Each nonzero such value has absolute norm at most $n^{dm} e^{(n-1)H}$, hence can create a modular return at only $O_\beta(1+m\ln n/n)$ primes of the dyad. Both possible widths can be counted. Since $H<\ln2$, the combined count is $o(X/\ln X)$. The native lane support estimate $|S_j(\beta)|\asymp_\beta e^{jH}j^{d-2}$ now gives (2) by multiplication over the independent lanes. [Prime order and simultaneous radical transfer](the-omission-fraction-at-the-growth-rate-of-a-salem-unit.md#simultaneous-control-over-the-radical-degrees)

Under the full collision conditioning, the lane pairs are independent and each has the ordinary conditional collision law at $\beta$. In any lane of length $j=k$ or $k+1$, the ordered pair consisting of the isolated tape and one chosen alternate has conditional probability at least $4^{-j}$, since this is its unconditional mass. If the full tapes are connected by $s$-site moves, their projections to each lane are connected by moves of at most $s$ sites in that lane's fixed native fiber. Take for example $c_\beta=aH/(4d)$ in (2), so that (3) holds at both lengths. The probability the pair is connected is then at most $\exp(-m4^{-(k+1)})$. Since $k\sim a\ln n$ and $a\ln4<1$, this tends to zero.

Finally take the finite ternary Laurent relations $U_i(\beta)=0$ whose integral Laurent linear combination is $P$, as constructed in the fixed-source completion proof. Their number and weights depend only on the seed. In any sufficiently long lane prescribe one first tape on which the signed support of $U_i$ is available for flipping after a shift. This first tape has conditional probability at least $4^{-(k+1)}$ by considering the identical ordered pair in the lane. Allocate a positive fraction of the lanes to each of the finitely many $i$. With conditional failure probability $O_\beta(\exp(-c'_\beta m4^{-(k+1)}))$, every flip is available at the sampled first tape on some original lane. Its signed difference is $U_i(T^m)$ up to a sign and a Laurent monomial. Each of these moves preserves the endpoint and every modular return is divisible by $P(T^m)$ after trimming. The integral Laurent combination of the $U_i(T^m)$ equals $P(T^m)$. Thus the moves of seed-dependent bounded weight available at this one tape have exactly the same monic Laurent gcd, with multiplicity, as the complete set of returns. This remains true when the second tape is in a different component at the larger radius in (2). [Finite signed relations generating the minimal polynomial](exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md#isolating-the-fixed-salem-polynomial)
