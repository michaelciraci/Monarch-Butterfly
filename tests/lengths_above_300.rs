// Too slow for Miri. tests/miri_safety.rs covers it.
#![cfg(not(miri))]

mod support;
use support::compare_with_rustfft;

// Powers of two
compare_with_rustfft!(length_512, 512);
compare_with_rustfft!(length_1024, 1024);
compare_with_rustfft!(length_2048, 2048);

// Twice a prime
compare_with_rustfft!(length_302, 302);
compare_with_rustfft!(length_314, 314);
compare_with_rustfft!(length_326, 326);
compare_with_rustfft!(length_334, 334);
compare_with_rustfft!(length_346, 346);
compare_with_rustfft!(length_358, 358);
compare_with_rustfft!(length_362, 362);
compare_with_rustfft!(length_382, 382);
compare_with_rustfft!(length_386, 386);
compare_with_rustfft!(length_394, 394);
compare_with_rustfft!(length_398, 398);

// Squares of primes
compare_with_rustfft!(length_361, 361);
compare_with_rustfft!(length_529, 529);
compare_with_rustfft!(length_841, 841);
compare_with_rustfft!(length_961, 961);
compare_with_rustfft!(length_1369, 1369);
compare_with_rustfft!(length_1681, 1681);
compare_with_rustfft!(length_1849, 1849);
compare_with_rustfft!(length_2209, 2209);
compare_with_rustfft!(length_2809, 2809);
compare_with_rustfft!(length_3481, 3481);
compare_with_rustfft!(length_3721, 3721);

// Primes above 200
compare_with_rustfft!(length_769, 769);
compare_with_rustfft!(length_1249, 1249);
compare_with_rustfft!(length_1609, 1609);
compare_with_rustfft!(length_2879, 2879);

// Multiples of primes above 200
compare_with_rustfft!(length_934, 934);
compare_with_rustfft!(length_1115, 1115);
compare_with_rustfft!(length_1255, 1255);

// Other lengths
compare_with_rustfft!(length_306, 306);
compare_with_rustfft!(length_325, 325);
compare_with_rustfft!(length_336, 336);
compare_with_rustfft!(length_343, 343);
compare_with_rustfft!(length_364, 364);
compare_with_rustfft!(length_400, 400);
compare_with_rustfft!(length_406, 406);
compare_with_rustfft!(length_473, 473);
compare_with_rustfft!(length_611, 611);
compare_with_rustfft!(length_625, 625);
compare_with_rustfft!(length_651, 651);
compare_with_rustfft!(length_656, 656);
compare_with_rustfft!(length_784, 784);
compare_with_rustfft!(length_1000, 1000);
compare_with_rustfft!(length_1016, 1016);
compare_with_rustfft!(length_1048, 1048);
compare_with_rustfft!(length_1072, 1072);
compare_with_rustfft!(length_1096, 1096);
compare_with_rustfft!(length_1111, 1111);
compare_with_rustfft!(length_1112, 1112);
compare_with_rustfft!(length_1134, 1134);
compare_with_rustfft!(length_1155, 1155);
compare_with_rustfft!(length_1175, 1175);
compare_with_rustfft!(length_1192, 1192);
compare_with_rustfft!(length_1208, 1208);
compare_with_rustfft!(length_1239, 1239);
compare_with_rustfft!(length_1250, 1250);
compare_with_rustfft!(length_1256, 1256);
compare_with_rustfft!(length_1304, 1304);
compare_with_rustfft!(length_1336, 1336);
compare_with_rustfft!(length_1356, 1356);
compare_with_rustfft!(length_1384, 1384);
compare_with_rustfft!(length_1432, 1432);
compare_with_rustfft!(length_1448, 1448);
compare_with_rustfft!(length_1528, 1528);
compare_with_rustfft!(length_1544, 1544);
compare_with_rustfft!(length_1576, 1576);
compare_with_rustfft!(length_1592, 1592);
compare_with_rustfft!(length_1715, 1715);
compare_with_rustfft!(length_1908, 1908);
compare_with_rustfft!(length_2310, 2310);
compare_with_rustfft!(length_3339, 3339);
