function res = run_sim(P)
  [t, S] = integrate(P);
  render_frames(t, S, P);
end


function [t, S] = integrate(P)
  t = 0;
  S = P.S0(:);
  dt = P.dt0;

  while t(end) < P.max_time && h > P.min_h
    if t(end) + dt > P.max_time
      dt = P.max_time - t(end);
    end

    s_full = rk4_step(S(end), dt, P);
    s_half = rk4_step(rk4_step(S(end), dt/2, P), dt/2, P);

    delta = max(abs(s_full - s_half));

    if delta > P.tol
      h = h / 2;
      continue;
    end

    t(end+1,1) = t(end) + h;
    S(end+1,:) = s_half;
  end
end

%% Fv - компонента по направлению движения
%% Fn - компонента перпендикулярная движению
function [Fv, Fn, M] = ring_forces(v, va, P)
  phi = P.phi_quad; w = P.w_quad;

  s = sin(phi); c = cos(phi);

  ur = va * P.r;
  uv = v + ur*s;
  un = v + un*c;
  u = hypot(uv, un);

  p = P.m * P.g / (2*pi * P.r) * (1 + 2 * P.mu0 * dt / P.r * c);
  mu = P.mu0 * (P.uref ./ u).^P.gamma .* (1 - P.beta * c);

  Fv = -P.r  * sum(w .* mu .* p .* uv ./ u);
  Fn = -P.r  * sum(w .* mu .* p .* un ./ u);
  M = -P.r^2 * sum(w .* mu .* p .*);
end

function [S'] = tk4_step(S, dt, P)
  %% TODO: сделать реальзый RK4

  x = S(1);
  y = S(2);
  a = S(3); %% угол поворота
  vx = S(4);
  vy = S(5);
  va = S(6); %% угловая скорость

  v = hypot(vx, vy); %% гипотенуза
  if v < 1e-12, ev = [1;0]; en = [0;1];
  else          ev = [vx; vy]/v; en = [-vy; vx]/v; end

  [Fv, Fn, M] = ring_forces(v, va, P);
  Flab = Fv*ev + Fn*en;

  ds = [vx; vy; om; Flab(1)/P.m; Flab(2)/P.m; M/P.Iz];
  S' = S + ds*dt;
end


function render_frames(t, S, P)

end
