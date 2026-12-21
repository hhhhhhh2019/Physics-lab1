function simulate(P)
  [t, S] = integrate(P);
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

    if delta > P.tol
      dt = dt / 2;
      continue;
    end

    t(end+1,1) = t(end) + dt;
    S(end+1,:) = s_half.';

    if hypot(S(end,4), S(end,5)) < P.min_v
      break;
    end
  end
end

%% Fv - компонента по направлению движения
%% Fn - компонента перпендикулярная движению
function [Fv, Fn, M] = ring_forces(v, va, P)
  phi = P.phi_quad; w = P.w_quad;

  s = sin(phi); c = cos(phi);

  ur = va * P.r;
  uv = v - ur*s;
  un =     ur*c;
  u = hypot(uv, un);

  p = P.m * P.g / (2*pi * P.r) * (1 + 2 * P.mu0 * P.h / P.r * c);
  mu = P.mu0 * (P.uref ./ u).^P.gamma .* (1 - P.beta * c);

  Fv = -P.r  * sum(w .* mu .* p .* uv ./ u);
  Fn = -P.r  * sum(w .* mu .* p .* un ./ u);
  M = -P.r^2 * sum(w .* mu .* p .* (-s .* uv + c .* un) ./ u);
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


function render_frames(t, S, P)
  set(0, 'defaultfigurevisible', 'off');

  fdir = P.frames_dir;
  if ~exist(fdir,'dir'), mkdir(fdir); end

  tl = linspace(0, t(end), P.num_frames);

  printf("\nall time: %f, dt: %f, fps: %f\n", t(end), t(end)/P.num_frames, P.num_frames/t(end));

  xl = interp1(t, S(:,1), tl);
  yl = interp1(t, S(:,2), tl);
  al = interp1(t, S(:,3), tl);

  th = linspace(0, 2*pi, 128);

  for k = 1:P.num_frames
    clf; hold on;

    axis equal;
    xlim([-1 6]); ylim([-1.26 1.26]);
    axis off;
    set(gca, 'position', [0 0 1 1]);

    if k > 1
      plot(xl(1:k), yl(1:k), '-');
    end

    plot(xl(k) + P.r*cos(th), yl(k) + P.r*sin(th), '-', 'color', [0.2 0.3 0.8]);
    plot([xl(k) xl(k) + P.r*cos(al(k))], [yl(k) yl(k) + P.r*sin(al(k))], '-', 'color', [0.2 0.3 0.8]);

    ## set(gca, 'position', [0, 0, 1, 1], 'tickdir', 'in');
    ## set(gcf, 'position', [100 100 P.frame_size]);
    print('-dpng', sprintf("-S%d,%d", P.frame_size(1), P.frame_size(2)), sprintf('%s/f%04d.png', fdir, k));
    hold off;
  end

  printf("\nrendering finised\n");
end


P = struct();
P.S0 = [0, 0, 0, 1, 0, 2]; # x, y, a, vx, vy, va
P.h = 0.055;
P.dt0 = 0.01;
P.max_time = 50;
P.min_dt = 0.0001;
P.min_v = 0.01;
P.tol = 0.0001;
N = 128;
P.phi_quad = linspace(0, 2*pi, N+1)(1:N);
P.w_quad = (2*pi/N)*ones(1,N);
P.r = 0.0625;
P.m = 19.96;
P.g = 9.81;
P.Iz = 0.19;
P.mu0  = 0.01;
P.beta = 0.12;
P.gamma = 0.3;
P.uref = 1;
P.frames_dir = "frames";
P.num_frames = 400;
P.frame_size = [1000, 360];

simulate(P);
%% ffmpeg -framerate <check fps in octave output> -i frames/f%04d.png -c:v libx264 -pix_fmt yuv420p stone.mp4
