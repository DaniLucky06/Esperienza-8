f_1 = [100,280,770,2100,6000,16700,46400,130e3,360e3,1e6];
f = [1e3,1800,3200,5800,10500,19000,34000,62000,110000,2e5];
f_d = [1000, 2900, 8300, 24000, 70000, 200000]; % per ogni distanza 

d = [2,4,8,10,20];
num_per_f = 8;


path = 'attaccati_giusta\vicini_';

[params, dParams] = multiMultiFitSinePoly(f, path, num_per_f);

mod_H = params(:, 2, 2) ./ params(:, 2, 1);
phi_H = unwrap(params(:, 3, 2) - params(:, 3, 1));

bode_plot(f, [mod_H, phi_H]);
figure;
plot(f, mod_H, '.');



