# Testing the outer annulus only at powers of two

Let $n=\lceil\log_2p\rceil$, let $x$ have order greater than $2n^2$ and put $\Phi_x(h)=n^{-1}\sum_{i<n}e_p(hx^i)$. To test all frequencies with directions of magnitude at most $2^J$, one needs only the powers $1,2,4,\ldots,2^J$ to attain the optimal exponent of the whole interval. In particular for every $\sigma>\log(2/\theta)/(3\log2)=0.1981049228\ldots$, where $\theta^3=\theta+1$ and $\theta>1$, the directions $2^j\le p^\sigma$ work at every sufficiently large prime. Here working means that for every eligible $x$ and $h\ne0$ some direction $u$ gives $|\Phi_x(hu)|<1-1/n$. For every smaller positive $\sigma$, even the full interval through $p^\sigma$ fails at infinitely many primes. These are prescribed integer directions and the condition on $x$ is the original polylogarithmic order cutoff. [Sharp radius for individual frequency directions](the-sharp-radius-for-a-fixed-number-of-unsigned-power-walk-tests.md) · [Optimal span using all the integers](the-integer-span-of-universal-tests-on-original-power-walks.md)

## The pointwise doubling argument

For angles $a_1,\ldots,a_n$ put $D(u)=1-|n^{-1}\sum_i e^{2\pi i u a_i}|^2$ and $b_n=1-(1-1/n)^2$. If the direction $u$ passes the outer-radius test $D(u)\le b_n$, then every pair at that direction has circular distance at most $1/3$. Indeed a pair at distance $d\le1/2$ has vector sum of modulus $2\cos(\pi d)$, and the other $n-2$ vectors have total modulus at most $n-2$. On the prime grid for $p>3$ the bound on distances is strict. Successive distances below $1/3$ under doubling cannot wrap, since $0\le d<1/3$ and $`\|2d\|<1/3`$ force $`\|2d\|=2d`$.

For tests at all $2^j$, $0\le j\le J$, every final pair distance is therefore exactly $2^J$ times its initial distance. This remains true for arbitrary real angles if $n\ge3$. In the equality case at any nonfinal stage, the other $n-2$ vectors must all point along the short-arc midpoint of a pair at distance $1/3$. After squaring, the full sum then has modulus $|n-3|<n-1$. Thus equality at a nonfinal stage cannot occur when every test passes.

For $0\le d\le1/3$, concavity gives $\sin(\pi d)\ge(3\sqrt3/2)d$, and $\sin(\pi d)\le\pi d$. Using $D(u)=4n^{-2}\sum_{i<j}\sin^2(\pi u(a_i-a_j))$ yields the pointwise bounds
```math
 D(1)\le b_n4^{-J}
 \ \Longrightarrow\ D(2^j)\le b_n\ (0\le j\le J)
 \ \Longrightarrow\ D(1)\le\frac{4\pi^2}{27}\,b_n4^{-J}.                 \tag{1}
```
The first implication uses $|\sin(qt)|\le q|\sin t|$ at each integer $q$. The constants do not depend on the multiplier, prime, window length or number of tests.

In particular at $k$ freely chosen starting directions, use the union of $k$ sequences $v_i,2v_i,\ldots,2^Jv_i$. The smallest required $2^J$ is within absolute constant factors of $\max(1,\sqrt{b_n/(1-r_p(k)^2)})$ for the radius $r_p(k)$ in the linked note. If $J=0$ suffices, use $2^J=1$. The assertion follows by applying (1) separately at every starting direction and optimizing. If the lists extend past the modulus, powers are interpreted modulo $p$ and the integer span still means $2^J$. At $k=1$, $\limsup (-\ln(1-r_p(1)))/(2n)=(\ln2-\ln\theta)/3$ gives the exponent in the introduction.

## Which geometric bases can test a general circular word?

For an integer $q\ge2$ put $\lambda_q=1-\cos(2\pi/(q+1))$. Given a fixed $0<\lambda<\lambda_q$, replace the radius by $1-\lambda/n$ and the directions by $1,q,\ldots,q^J$. At all sufficiently large $n$, simultaneous passage forces $D(1)\le C_{q,\lambda}[1-(1-\lambda/n)^2]q^{-2J}$. This holds for all circular words. When $\lambda\ge\lambda_q$ there are distinct-site prime-grid words with $J\to\infty$ passing every test and $n D(1)$ bounded away from zero. Thus at the radius $1-1/n$, doubling is the only integer base giving this pointwise implication for arbitrary words.

Here are details for the strict upper implication. At time $j$ write $z_i=e^{2\pi i q^j a_i}$, let $m$ be their mean, and take the unit vector $w=m/|m|$ as the reference angle. The sum of individual real-part deficits about $w$ is $n(1-|m|)\le\lambda$. The centered deviations $t_{i,j}$ in turns thus all lie in $[-R,R]$, with $R=(2\pi)^{-1}\arccos(1-\lambda)<1/(q+1)$. The next reference angle differs from the $`q`$th power of the current one by $O_{q,\lambda}(1/n)$ turns. Indeed for the rotated numbers $z_i/w=1+v_i$ we have $|v_i|\le2$, $|\mathbb E_i v_i|\le\lambda/n$ and $\mathbb E_i|v_i|^2\le2\lambda/n$. Binomial expansion now gives $\mathbb E_i(1+v_i)^q=1+O_{q,\lambda}(1/n)$.

Hence $qt_{i,j}-t_{i,j+1}$ equals the reference-angle error modulo an integer. Its absolute value is at most $(q+1)R<1$, with a fixed strict margin, so the integer is zero for large $n$. Subtracting the identities at two sites gives exact multiplication of their real differences by $q$ at every stage. At the last stage all these differences have magnitude at most $2R<1$. On this compact interval $\sin^2(\pi t)\ge c_{q,\lambda}t^2$. The pairwise identity for $D$ proves the bound.

For the reverse example, take $n-1$ phases at zero and the last at $1/(q+1)$. Successive $`q`$th powers alternate between this angle and its negative. The unnormalized sum has squared modulus $(n-\lambda_q)^2+\sin^2(2\pi/(q+1))$, so the modulus exceeds $n-\lambda_q$ by at least $c_q/n$. To obtain distinct sites on a prime grid with $n=\lceil\log_2 p\rceil$, use $0,1/p,\ldots,(n-2)/p$ and round the last angle to the nearest multiple of $1/p$. Through $J=\lfloor\ln(p)/(3\ln q)\rfloor$ the sums change by $O(n^2 q^J/p)=o(1/n)$. Every test still passes, while $nD(1)\to2\lambda_q$. These examples concern general words. The sharp integer-span statement for actual geometric prime lists follows separately from the fixed-source radius theorem.
