#include "../core/head.h"

random_device seed_gen;
mt19937 engine(seed_gen());

#include "../core/time.h"
#include "../core/math.h"
#include "../core/miller_rabin.h"
//#include "../core/pollard_rho.h"
//#include "../core/trial_divition.h"
#include "../core/card.h"
#include "../core/hand.h"
#include "../core/max_prime.h"
#include "../core/min_prime.h"
#include "../core/search_composite.h"

int main() {
	int64_t t_start = get_time_ns();

	int n = 246;
	vector<pair<string,string>> v(n);
	for (auto& [s, t] : v) {
		cin >> s >> t;
	}

	for (auto& [s, t] : v) {
		bigint ans = max_prime(hand(s));
		bigint b = str_to_int(t);
		cout << ans << endl;
		// if (ans < 2 && b < 2) continue;
		// if (ans == b) continue;
		// cout << ans << " " << b << endl;
	}

	int64_t t_end = get_time_ns();
	cout << fixed << setprecision(6);
	cout << (t_end - t_start) / 1e9 << "[s]" << endl;
}
