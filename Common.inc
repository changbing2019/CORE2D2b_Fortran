        common/control/iswitch,itemp,njacob,iowrite(nfiles)

        common/control2/ispia,inibound

        common/bases/stqb(msec,mpri,mbas),ekcoefb(msec,5,mbas),
     +     ekb(msec,mbas),nbb(maqt,mbas),nwb(mbas),neb(mbas),
     +     nhb(mbas),nohb(mbas),ndb(mbas),nbas

        common/kincons/pcat(mmin,nrk,maqt+2),dcm(mmin,mpri),               !10/nov/99 kin zh
     +     rk(mmin,nrk),dins(mmin,nrk),fora(mmin,nrk),ea(mmin),            !      .
     +     thresh(mmin),aream2(mmin),ck1(mmin),ck2(mmin),rkf(mmin),        !      .
     +     ck1h(mmin),ck2h(mmin),rkh(mmin),eah(mmin),deph(mmin),           !      .
     +     ck1oh(mmin),ck2oh(mmin),rkoh(mmin),eaoh(mmin),depoh(mmin),      !      .
     +     cr(mpri),idep(mmin),nkin(mmin)                                  !10/nov/99 kin zh     


        common/names/napri(mpri),naaqx(maqx),naaqt(maqt),namin(mmin),
     +     nagas(mgas),naexc(mexc),naexc2(mexc),naads(mads),selectr        !10/nov/99 naexc2 is new zh

        common/chemcons/vmin(mmin),a0(maqt),zd(mads),z(maqt),              !10/nov/99 kin zh
     +     imeq(mmin),npri,naqx,nmin,nmineq,nminkin,ngas,ne,nw,            !      .
     +     nh,noh,nco2,nd,nads,nexc,nx,iex,nxx,no2,                        !10/nov/99 kin zh
     +     nh2                                                             !11/nov luis
        common/chemnode/stqg(mgas,mpri),stqm(mmin,mpri),stqs(maqx,mpri),
     +     gamtx(maqt,mnod),si2bis(mmin,mnod),cgnodbis(mgas,mnod),
     +     cp(mpri),ct(maqt),tt(mpri),cs(maqx),u2(mpri),zp(mpri),
     +     zs(maqx),gamp(mpri),gams(maqx),gamt(maqt),cm(mmin),
     +     cmg(mgas),cginit(mgas),cg(mgas),si2(mmin),sig2(mgas),
     +     eks(maqx),ekm(mmin),ekg(mgas),vecstr(mnod),csinit(maqx),
     +     amolh2o,ph2,gamh2o,acth2o,acth2olog,amolh2olog,gamh2olog,
     +     nbp(mpri),nbs(maqx)

        common/dchemnode/dcs(maqx,mpri),du2(mpri,mpri),
     +     dgamp(mpri,mpri),dgams(maqx,mpri),dgamt(maqt,mpri),
     +     dsi2(mmin,mpri),dsig2(mgas,mpri),
     +     dct(maqt,mpri),dcp(mpri,mpri)                                   !10/nov/99 kin zh

        common/exchnode/cx(mexc),dcx(mexc,mpri),ceca(mexc),cec2,           !10/nov/99 ceca is new zh
     +     stqx(mexc,mpri),nbx(mexc),ekx(mexc),aekx(mexc,4)                !10/nov/99 aekx is new zh

        common/inter/ind_c                                                 !10/nov/99 new line zh

        common/adsnode/cd(mads),dcd(mads,mpri),tads2,supadn2,adfactor,
     +     stqd(mads,mpri),ekd(mads),phip2,phip2new

        common/physics/tc2,phi2

        common/poros/phi3,iotpa2

        common/chemgrid/ibas(mnod),c(mnod,maqt),u(mnod,mpri),ph(mnod),
     +     p(mnod,mmin),si(mnod,mmin),g(mnod,mgas),cgnod(mnod,mgas),
     +     aream(mnod,mmin),x(mnod,mexc),sads(mnod),psi(mnod),
     +     cec(mnod),d(mnod,mads),tads(mnod),supadn(mnod),phip(mnod),
     +     pinit(mnod,mmin),ub(mbound,mpri),ur(mrech,mpri),ngtype

        common/transport/phi(mnod),izoneiw(mnod),izonebw(mnod),
     +     izonerw(mnod),izonem(mnod),izoneg(mnod),izoned(mnod),
     +     izonex(mnod),nnod

        common/heattran/tc(mnod),t0(mnod),tbound(mbound),trp(mrech)

        common/convergence/maxitpfl,maxitptr,maxitpch,maxitpad,
     +                     tolfl,toltr,tolch,tolad

        common/restart/ireturn,irestart,nbwtype,nrwtype,iterat,
     +                 iterstop,inodbal,ichkMs,kliter                                  !10/nov/99 inodbal, kliter are new zh

        common/iteration/averitch,averitad,countad,iterfl,itermod,
     +         itertr,iterch,maxitch,iterad,maxitad,maxnodech                   !10/nov/99 maxnodech is new zh

        common/datetime/day

        common/eh/alogkeh(8),alogfo2(8),coefeh(5),coefo2(5)

        common/gas/alogkch4(8),alogkco2(8),alogkh2(8),coefch4(5),
     1             coefco2(5),coefh2(5)
	    common/codeid/code


        character*20 napri,naaqx,naaqt,namin,nagas,naexc,naads,naexc2           !10/nov/99 naexc2 is new zh
        character*24 day
		character*30 code                                                       !10/nov/99 new line zh
        character*1 selectr
