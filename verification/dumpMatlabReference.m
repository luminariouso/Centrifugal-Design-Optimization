function dumpMatlabReference(outFile)
% DUMPMATLABREFERENCE  Write the MATLAB results that the independent Python
% checks compare against, as JSON (SI units, angles in rad).
%
%   dumpMatlabReference('matlab_reference.json')
%
% Cases: JetCat and NASA presets in mode 1, and the JetCat duty in mode 3
% (PR 3.6, 0.9 kg/s, r2max 63.5 mm). Run it again after any change to the
% package, then: python3 independent_chain.py matlab_reference.json
%
% FORMULATION  'legacy', named explicitly: independent_chain.py transcribes
%   those forms. The published forms D1 to D4 are checked by
%   dumpSourceCases.m with independent_sources.py.
here = fileparts(mfilename('fullpath'));  addpath(fileparts(here));  addpath(here);
ws = warning('off', 'all');
base = [{'opts.export.writeCSV',false,'opts.export.writeBladeGen',false,'opts.export.writeSurfaces',false}, sourceOptions('legacy')];
C = {};
C{1} = {'jetcat_m1', meanlineConfig(1,'model','jetcat',base{:})};
C{2} = {'nasa_m1',   meanlineConfig(1,'model','nasa',base{:})};
C{3} = {'jetcat_m3', meanlineConfig(3,'m_dot',0.9,'PR',3.6,'opts.designPoint.r2max',0.0635,base{:})};
fid = fopen(outFile, 'w'); fprintf(fid,'{');
for c=1:3
  cfg=C{c}{2}; d=meanlineSolve(cfg); in=d.inlet; s=in.state; o=d.outer; g=d.geom; t=d.throat; k=d.coeff; tt=d.tipTransition; df=d.diffuser; st=d.stage; cr=d.corr;
  v = struct('m_dot',cfg.m_dot,'N',cfg.N,'r2',cfg.r2,'r1h',cfg.r1h,'T01',cfg.T0_1,'P01',cfg.P0_1,'alpha1p',cfg.opts.inlet.alpha1p_bar_deg,'PRt',cfg.PR, ...
   'phi',k.phi,'I',k.I,'I_B',k.I_B,'mu_p',k.mu_p,'eta_p_corr',k.eta_p_corr,'U2',d.duty.U2, ...
   'r1s',in.r1s,'r1m',in.r1m,'beta1h',in.beta1h,'beta1s',in.beta1s,'i1h',in.i1h,'i1s',in.i1s,'tB1',in.tB1,'Cm1',s.Cm1,'rho1',s.rho1,'T1',s.T1,'W1m',s.W1m,'W1s',s.W1s,'M1s_rel',s.M1s_rel,'mdot_calc',in.mdot_calc, ...
   'Zfree',d.outer_free.ZI,'Z',o.ZI,'beta2',o.beta2,'sigma',o.sigma,'lambda',o.lambda,'Klam',o.Klam,'BL',o.BL,'alpha2',o.alpha2,'Cu2',o.Cu2,'Cm2',o.Cm2,'T02',o.T02,'P02',o.P02,'T2',o.T2,'P2',o.P2,'rho2',o.rho2,'A2',o.A2,'b2',o.b2,'deHaller',o.deHaller,'LB',o.LB,'epsLim',o.epsLim, ...
   'dEta_Re',cr.dEta_Re,'dEta_cl',cr.dEta_cl,'dEta',cr.applied,'Re',cr.Re, ...
   'dzI',g.dzI,'RC',g.RC,'L2',g.L2,'b2geo',g.b2geo,'K',g.K,'betaBarH',g.betaBarH,'wrap_h',g.theta_h(end),'wrap_s',g.theta_s(end),'s_hub',g.s_hub,'s_shr',g.s_shr,'bRc',g.bRc,'tB2',g.tB2, ...
   'A_th',t.A_th,'A_raw',t.A_raw,'A_LE',t.A_LE,'r_rms',t.r_rms,'mdot_choke',t.mdot_choke_geo,'margin',t.margin_geo,'x',t.x_contraction,'Cr',t.Cr,'Astar',t.Astar,'CrRatio',t.CrRatio,'rho_star',t.rho_star,'a_star',t.a_star, ...
   'Qin',tt.Q_in,'ttCm',tt.Cm,'ttP2',tt.P2,'ttdP0',tt.dP0,'ttM',tt.M,'Cp',df.Cp,'P05',df.P05,'alpha5',df.alpha5,'M5',df.M5, ...
   'PR_imp',st.PR_imp,'PR_stage',st.PR_stage,'eta_p_imp',st.eta_p_imp,'eta_p_stage',st.eta_p_stage,'eta_s_stage',st.eta_s_stage,'eta_p_target',st.eta_p_target);
  f=fieldnames(v); fprintf(fid,'%s"%s":{', pick(c>1,',',''), C{c}{1});
  for i=1:numel(f), fprintf(fid,'%s"%s":%.12g', pick(i>1,',',''), f{i}, v.(f{i})); end
  fprintf(fid,',"width":[%s],"zeta":[%s],"r_mid":[%s],"r_span":[%s],"beta1_span":[%s]}', list(t.width), list(t.zeta), list(t.r_mid), list(in.r_span), list(in.beta1_span));
end
fprintf(fid, '}');  fclose(fid);
warning(ws);
end

function s = pick(c, a, b)
if c, s = a; else, s = b; end
end

function s = list(x)
s = sprintf('%.12g,', x);  s = s(1:end-1);
end
