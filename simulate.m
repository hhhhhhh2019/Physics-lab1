1;
function simulate(P)
  if ~exist(P.result_dir,'dir'), mkdir(P.result_dir); end

  tic;
  [t, S] = integrate(P);
  fprintf('x = %.6f, y = %.6f, v=%6.f, omega = %.6f\n', S(end, 1), S(end,2), hypot(S(end,4), S(end,5)), abs(S(end,6)));
  time_integrate = toc;
  printf('Время интегрирования: %f с\n', time_integrate);

  fid = fopen(sprintf("%s/result", P.result_dir), "w");
  fprintf(fid, "Квадратура: %s %d\n", P.quad_kind, P.quad_N);
  fprintf(fid, "Время интегрирования: %f с\n", time_integrate);
  fprintf(fid, "Отклонение от прямой: %f\n", S(end,2));
  fflush(fid);

  tic;
  fps = render_frames(t, S, P);
  printf('Время рендера: %.3f с\n', toc);

  fprintf(fid, "fps: %f\n", fps);
  fclose(fid);
end


function [t, S] = integrate(P)
  t = 0;
  S = P.S0(:).';
  dt = P.dt0;

  while t(end) < P.max_time && dt > P.min_dt
    if t(end) + dt > P.max_time
      dt = P.max_time - t(end);
    end

    S_curr = S(end,:).';

    s_full = rk4_step(S_curr, dt, P);
    s_half = rk4_step(rk4_step(S_curr, dt/2, P), dt/2, P);

    delta = max(abs(s_full - s_half)) / 15;
    fac = 0.9*(P.tol/delta)^(1/5);

    if delta > P.tol
      dt = dt * max(0.2, min(0.5, fac));
      continue;
    end

    t(end+1,1) = t(end) + dt;
    S(end+1,:) = s_half.';

    dt = dt * min(2, max(0.5, fac));

    if hypot(S(end,4), S(end,5)) < P.min_v && abs(S(end,6)) < P.min_omega
      break;
    end
  end
end

function Fv_q = calc_Fv(phi, v, va, P)
  s = sin(phi); c = cos(phi);

  ur = va * P.r;
  uv = v - ur*s;
  un =     ur*c;
  u = hypot(uv, un);
  u_reg = hypot(u, P.us);

  p = P.m * P.g / (2*pi * P.r) * (1 + 2 * P.mu0 * P.h / P.r * c);
  mu = P.mu0 * (P.uref ./ (u + P.us)).^P.gamma .* (1 - P.beta * c);

  Fv_q = -P.r * (mu .* p .* uv ./ u_reg);
end

function Fn_q = calc_Fn(phi, v, va, P)
  s = sin(phi); c = cos(phi);

  ur = va * P.r;
  uv = v - ur*s;
  un =     ur*c;
  u = hypot(uv, un);
  u_reg = hypot(u, P.us);

  p = P.m * P.g / (2*pi * P.r) * (1 + 2 * P.mu0 * P.h / P.r * c);
  mu = P.mu0 * (P.uref ./ (u + P.us)).^P.gamma .* (1 - P.beta * c);

  Fn_q = -P.r * (mu .* p .* un ./ u_reg);
end

function Mz_q = calc_Mz(phi, v, va, P)
  s = sin(phi); c = cos(phi);

  ur = va * P.r;
  uv = v - ur*s;
  un =     ur*c;
  u = hypot(uv, un);
  u_reg = hypot(u, P.us);

  p = P.m * P.g / (2*pi * P.r) * (1 + 2 * P.mu0 * P.h / P.r * c);
  mu = P.mu0 * (P.uref ./ (u + P.us)).^P.gamma .* (1 - P.beta * c);

  Mz_q = -P.r^2 * (mu .* p .* (-s .* uv + c .* un) ./ u_reg);
end

%% Fv - компонента по направлению движения
%% Fn - компонента перпендикулярная движению
function [Fv, Fn, Mz] = ring_forces(v, va, P)
  phi = P.phi_quad; w = P.w_quad;

  Fv = sum(calc_Fv(phi, v, va, P) .* w);
  Fn = sum(calc_Fn(phi, v, va, P) .* w);
  Mz = sum(calc_Mz(phi, v, va, P) .* w);
end

function S1 = rk4_step(S, dt, P)
  k1 = state_derivative(S, P);
  k2 = state_derivative(S + dt*k1/2, P);
  k3 = state_derivative(S + dt*k2/2, P);
  k4 = state_derivative(S + dt*k3, P);

  S1 = S + dt/6 * (k1 + 2*k2 + 2*k3 + k4);
end

function ds = state_derivative(S, P)
  vx = S(4);
  vy = S(5);
  va = S(6);

  v = hypot(vx, vy);
  if v < 1e-12
    ev = [1; 0];
    en = [0; 1];
  else
    ev = [vx; vy] / v;
    en = [-vy; vx] / v;
  end

  [Fv, Fn, M] = ring_forces(v, va, P);
  Flab = Fv*ev + Fn*en;

  ds = [vx; vy; va; Flab(1)/P.m; Flab(2)/P.m; M/P.Iz];
end

function [xlimv, ylimv] = make_limits(xl, yl, P)
  xmin = min(xl) - P.r;
  xmax = max(xl) + P.r;
  ymin = min(yl) - P.r;
  ymax = max(yl) + P.r;

  w = xmax - xmin;
  h = ymax - ymin;

  cx = 0.5 * (xmin + xmax);
  cy = 0.5 * (ymin + ymax);

  target = P.frame_size(1) / P.frame_size(2);
  if w / h < target
    w = target * h;
  else
    h = w / target;
  end

  xlimv = cx + [-w/2, w/2];
  ylimv = cy + [-h/2, h/2];
end

function fps = render_frames(t, S, P)
  fdir = P.result_dir;

  tl = linspace(0, t(end), P.num_frames);

  xl = interp1(t, S(:,1), tl);
  yl = interp1(t, S(:,2), tl);
  al = interp1(t, S(:,3), tl);

  th = linspace(0, 2*pi, 128);

  [xlimv, ylimv] = make_limits(xl, yl, P);

  dpi = 100;
  fig = figure("visible", "off");
  set(fig, 'paperunits', 'inches', 'papersize', P.frame_size / dpi, 'paperposition', [0, 0, P.frame_size / dpi]);

  params_text = sprintf("\\mu_0 = %g, \\beta = %g, \\gamma = %g", P.mu0, P.beta, P.gamma);

  for k = 1:P.num_frames
    clf; hold on;

    axis equal;
    xlim(xlimv); ylim(ylimv);
    box on;
    set(gca, 'tickdir', 'in');
    set(gca, 'xaxislocation', 'bottom', 'yaxislocation', 'left');
    set(gca, 'position', [0.05 0.12 0.93 0.86]);

    if k > 1
      plot(xl(1:k), yl(1:k), '-');
    end

    plot(xl(k) + P.r*cos(th), yl(k) + P.r*sin(th), '-', 'color', [0.2 0.3 0.8]);
    plot([xl(k) xl(k) + P.r*cos(al(k))], [yl(k) yl(k) + P.r*sin(al(k))], '-', 'color', [0.2 0.3 0.8]);

    text(0.02, 0.98, params_text, ...
         'units', 'normalized', ...
         'horizontalalignment', 'left', ...
         'verticalalignment', 'top', ...
         'fontsize', 10, ...
         'fontname', 'monospace', ...
         'backgroundcolor', [1 1 1], ...
         'edgecolor', [0.7 0.7 0.7], ...
         'margin', 4);

    print(fig, '-dpng', sprintf('-r%d', dpi), sprintf('%s/f%04d.png', fdir, k));
    hold off;
  end

  fps = P.num_frames/t(end);

  printf("\nrendering finised\n");
end


function [phi, w] = make_quad(kind, N)
  switch kind
    case 'trap'
      phi = linspace(0, 2*pi, N+1)(1:N);
      w = (2*pi/N)*ones(1,N);
    case 'simp'
      if mod(N,2) ~= 0
        N = N + 1;
      end
      h = 2*pi/N;
      phi = (0:N) * h;
      w = (h/3) * [1, repmat([4, 2], 1, N/2 - 1), 4, 1];
    case 'gl'
      if N == 1
        phi = pi; w = 2*pi;
        return;
      end
      i = 1:N-1;
      b = i ./ sqrt(4*i.^2 - 1);
      J = diag(b, 1) + diag(b, -1);
      [V, D] = eig(J);
      x = diag(D);
      [x, idx] = sort(x);
      wgl = 2 * (V(1, idx).^2);
      phi = pi * (x + 1);
      w   = pi * wgl(:).';
    otherwise
      error('make_quad: неизвестный kind = %s', kind);
  end

  phi = phi(:).';
  w   = w(:).';
end


function P = param_washer_default(P)
  P.h = 0.055;
  P.r = 0.0625;
  P.m = 19.96;
  P.Iz = 0.19;
  P.mu0  = 0.01;
  P.beta = 0.5;
  P.gamma = 0.3;
  P.uref = 1;
  P.us = 0.0001; % скорость регуляризации
end

function P = param_populate_quad(P)
  [P.phi_quad, P.w_quad] = make_quad(P.quad_kind, P.quad_N);
end


function [Fv, Fn, Mz] = quad_referce(v, om, P)
  wp = [];
  ur = om*P.r;
  if abs(ur) > 0 && abs(v) > 0
    if v*ur > 0, wp = pi/2; else wp = 3*pi/2; end
  end

  edges = unique([0, wp, 2*pi]);

  Fv = 0;
  Fn = 0;
  Mz = 0;

  opts = {'AbsTol', 1e-13, 'RelTol', 1e-13, 'MaxIntervalCount', 2e5};

  for i = 1:numel(edges)-1
    Fv = Fv + quadgk(@(phi) calc_Fv(phi, v, om, P), edges(i), edges(i+1), opts{:});
    Fn = Fn + quadgk(@(phi) calc_Fn(phi, v, om, P), edges(i), edges(i+1), opts{:});
    Mz = Mz + quadgk(@(phi) calc_Mz(phi, v, om, P), edges(i), edges(i+1), opts{:});
  end
end

function quad_errors()
  v = 1;
  om = 15;

  P = struct();
  P.g = 9.81;
  P = param_washer_default(P);

  n = 100;
  Nl = 1:n;
  errors = struct();
  errors = struct(
               "trap", zeros(1, n),
               "simp", zeros(1, n),
               "gl",   zeros(1, n)
             );

  [Fv_ref, Fn_ref, Mz_ref] = quad_referce(v, om, P);

  for kind = {"trap", "simp", "gl"}
    for N = Nl
      P.quad_kind = kind{1};
      P.quad_N = N;
      P = param_populate_quad(P);

      [Fv, Fn, Mz] = ring_forces(v, om, P);

      eFv = abs(Fv - Fv_ref) / abs(Fv_ref);
      eFn = abs(Fn - Fn_ref) / abs(Fn_ref);
      eMz = abs(Mz - Mz_ref) / abs(Mz_ref);
      error = eFv + eFn + eMz;

      errors.(P.quad_kind)(N) = error;

      printf("%s %d %f\n", P.quad_kind, P.quad_N, error);
    end
  end

  w = 12;
  h = 7.5;
  fig = figure("visible", "off");
  hold on;
  grid on;
  plot(Nl, errors.("trap"), 'r');
  plot(Nl, errors.("simp"), 'g');
  plot(Nl, errors.("gl"), 'b');
  legend({"Трапеции", "Симпсон", "Гаусс-Лежандр"}, "FontSize", 8, "location", "northeast");
  set(fig, "PaperUnits", "centimeters", "PaperSize", [w, h], "PaperPosition", [0, 0, w, h]);
  print(fig, '-dpdf', "quadr");
end

quad_errors();


function draw_tension()
  N = 32;
  R = 0.0625;

  v = 1;
  om = 15;
  P = struct();
  P.g = 9.81;
  P = param_washer_default(P);
  P.beta = 0.5;
  P.r = R;

  phi = linspace(0, 2*pi, N+1)(1:N);

  Cl = linspace(0, 2*pi, 128);

  fig = figure("visible", "off");
  hold on;
  axis equal;
  axis off;

  plot(cos(Cl)*R, sin(Cl)*R, '-', 'color', [0.2, 0.3, 0.8]);
  plot([0; R*cos(0)], [0; R*sin(0)], '-', 'color', [0.2, 0.3, 0.8]);
  plot([0; R*cos(0.5)], [0; R*sin(0.5)], '-', 'color', [0.2, 0.3, 0.8]);

  Fv = calc_Fv(phi, v, om, P) * 0.1;
  Fn = calc_Fn(phi, v, om, P) * 0.1;

  x = R*cos(phi); y = R*sin(phi);

  h = quiver(x, y, Fv, Fn, 0, 'color', [0.85, 0.2, 0.2], 'linewidth', 1.2);
  set(h, 'maxheadsize', 0.1);

  w = 10;
  h = 10;
  set(fig, "PaperUnits", "centimeters", "PaperSize", [w, h], "PaperPosition", [0, 0, w, h]);
  print(fig, '-dpdf', "forces");
end

draw_tension();

function just_demonstration()
  P = struct();
  P.g = 9.81;

  P.dt0 = 0.0001;
  P.max_time = 50;
  P.min_dt = 0.000001;
  P.min_v = 0.0001;
  P.min_omega = 0.0001;
  P.tol = 1e-7;

  P.quad_N = 512;
  P.quad_kind = 'trap';

  P = param_washer_default(P);
  P = param_populate_quad(P);

  P.S0 = [0, 0, 0, 2, 0, 3]; # x, y, a, vx, vy, va

  P.result_dir = "simulation";
  P.num_frames = 2000;
  P.frame_size = [2000, 400];

  printf("\n");
  simulate(P);
end

just_demonstration();

function get_round()
  P = struct();
  P.g = 9.81;

  P.dt0 = 0.0001;
  P.max_time = 50;
  P.min_dt = 0.000001;
  P.min_v = 0.0001;
  P.tol = 1e-7;

  P.quad_N = 256;
  P.quad_kind = 'trap';

  P = param_washer_default(P);
  P = param_populate_quad(P);

  alpha = -0.07;
  v = 2;

  P.S0 = [0, 0, 0, v * cos(alpha), v * sin(alpha), 3]; # x, y, a, vx, vy, va

  P.result_dir = "get_round";
  P.num_frames = 400;
  P.frame_size = [1600, 320];

  printf("\n");
  simulate(P);
end

## get_round();
% ffmpeg -i frames/f%04d.png -vf "format=yuv420p" -crf 16 -movflags +faststart -r 60 -framerate <fps> stone.mp4
