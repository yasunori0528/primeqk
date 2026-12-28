# pollard_rho

## Code

[pollard_rho.h](../core/pollard_rho.h)

## Depends on

[math.h](../core/math.h)

[miller_rabin.h](../core/miller_rabin.h)

## Required by

[max_prime.h](../core/max_prime.h)

[min_prime.h](../core/min_prime.h)

```cpp
vector<T> pollard_rho(T x)
```

非負整数 $x$ の素因数分解を [Pollard's rho algorithm](https://ja.wikipedia.org/wiki/%E3%83%9D%E3%83%A9%E3%83%BC%E3%83%89%E3%83%BB%E3%83%AD%E3%83%BC%E7%B4%A0%E5%9B%A0%E6%95%B0%E5%88%86%E8%A7%A3%E6%B3%95) を用いて行います．

## 計算量

$\tilde{O}(x^{1/4})$
