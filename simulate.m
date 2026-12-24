function simulate(P)
  tic;
  [t, S] = integrate(P);
  printf('Время интегрирования: %.3f с\n', toc);
  render_frames(t, S, P);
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

    if hypot(S(end,4), S(end,5)) < P.min_v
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

  p = P.m * P.g / (2*pi * P.r) * (1 + 2 * P.mu0 * P.h / P.r * c);
  mu = P.mu0 * (P.uref ./ u).^P.gamma .* (1 - P.beta * c);

  Fv_q = -P.r * (mu .* p .* uv ./ u);
end

function Fn_q = calc_Fn(phi, v, va, P)
  s = sin(phi); c = cos(phi);

  ur = va * P.r;
  uv = v - ur*s;
  un =     ur*c;
  u = hypot(uv, un);

  p = P.m * P.g / (2*pi * P.r) * (1 + 2 * P.mu0 * P.h / P.r * c);
  mu = P.mu0 * (P.uref ./ u).^P.gamma .* (1 - P.beta * c);

  Fn_q = -P.r * (mu .* p .* un ./ u);
end

function Mz_q = calc_Mz(phi, v, va, P)
  s = sin(phi); c = cos(phi);

  ur = va * P.r;
  uv = v - ur*s;
  un =     ur*c;
  u = hypot(uv, un);

  p = P.m * P.g / (2*pi * P.r) * (1 + 2 * P.mu0 * P.h / P.r * c);
  mu = P.mu0 * (P.uref ./ u).^P.gamma .* (1 - P.beta * c);

  Mz_q = -P.r^2 * (mu .* p .* (-s .* uv + c .* un) ./ u);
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

function render_frames(t, S, P)
  fdir = P.frames_dir;
  if ~exist(fdir,'dir'), mkdir(fdir); end

  tl = linspace(0, t(end), P.num_frames);

  printf("\nall time: %f, dt: %f, fps: %f\n", t(end), t(end)/P.num_frames, P.num_frames/t(end));

  xl = interp1(t, S(:,1), tl);
  yl = interp1(t, S(:,2), tl);
  al = interp1(t, S(:,3), tl);

  th = linspace(0, 2*pi, 128);

  [xlimv, ylimv] = make_limits(xl, yl, P);

  dpi = 100;
  fig = figure();
  set(fig, 'visible', 'off');
  set(fig, 'paperunits', 'inches', 'papersize', P.frame_size / dpi, 'paperposition', [0, 0, P.frame_size / dpi]);

  for k = 1:P.num_frames
    clf; hold on;
    printf("%d\n", k);

    axis equal;
    xlim(xlimv); ylim(ylimv);
    ## axis off;
    box on;
    set(gca, 'tickdir', 'in');
    set(gca, 'xaxislocation', 'bottom', 'yaxislocation', 'left');
    set(gca, 'position', [0.05 0.12 0.93 0.86]);

    if k > 1
      plot(xl(1:k), yl(1:k), '-');
    end

    plot(xl(k) + P.r*cos(th), yl(k) + P.r*sin(th), '-', 'color', [0.2 0.3 0.8]);
    plot([xl(k) xl(k) + P.r*cos(al(k))], [yl(k) yl(k) + P.r*sin(al(k))], '-', 'color', [0.2 0.3 0.8]);

    print(fig, '-dpng', sprintf('-r%d', dpi), sprintf('%s/f%04d.png', fdir, k));
    hold off;
  end

  printf("\fps: %f\n", P.num_frames/t(end));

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
end


function P = param_washer_default(P)
  P.h = 0.055;
  P.r = 0.0625;
  P.m = 19.96;
  P.Iz = 0.19;
  P.mu0  = 0.01;
  P.beta = 0.12;
  P.gamma = 0.3;
  P.uref = 1;
end

function P = param_populate_quad(P, kind, N)
  [P.phi_quad, P.w_quad] = make_quad(kind, N);
end


P = struct();
P.g = 9.81;

P.dt0 = 0.001;
P.max_time = 50;
P.min_dt = 0.00001;
P.min_v = 0.001;
P.tol = 1e-12;

P = param_washer_default(P);
P = param_populate_quad(P, 'simp', 128);

P.S0 = [0, 0, 0, 2, 0, 2]; # x, y, a, vx, vy, va

P.frames_dir = "frames";
P.num_frames = 800;
P.frame_size = [1500, 200];

printf("\n");
simulate(P);
%% ffmpeg -i frames/f%04d.png -vf "pad=3002:800:0:0:black,format=yuv420p" -crf 16 -movflags +faststart -r 60 -framerate <fps> stone.mp4
