"""Replace or capture the 626 cooling-to-space solve, band merge and GCM remapping."""


def patch_nlte(source, capture=False):
    a = source.index("subroutine nlte_tcool(iBlock)")
    b = source.index("end subroutine nlte_tcool", a)
    body = source[a:b]
    unit = "audit_unit" if capture else "request_unit"
    uses = "  use iso_fortran_env, only: int32, real64\n"
    if not capture:
        uses += "  use JuliaColumnWire, only: begin_request, request_unit, reply_unit\n"
    body = body.replace("  implicit none", uses + "  implicit none\n  integer :: audit_unit", 1)
    i = body.index("        call NLTEdlvr11_FB626CTS ( hr110CTS , nl_cts_real )")
    p = body.index("        ! Interpol to original Pgrid", i)
    q = body.index("        call interdp_limits (aux2gcmd", p)
    j = body.index("     enddo  !-------- END OF MAIN LONGITUDE LOOP", q)
    lines = (["open(newunit=audit_unit,file='nlte.bin',status='unknown',position='append',access='stream',form='unformatted')",
              "write(audit_unit) 13_int32"] if capture else ["call begin_request(13)"])
    lines += [f"write({unit}) int([n_gcm,nl,nl_cts_real,nl_cts,jlowerboundary,jtopCTS],int32)"]
    vals = ["auxgcmd", "zld", "hr110", "hr210", "hr310", "hr410", "hr121"]
    vals += [x+"(1:nl_cts_real)" for x in
             ("t_cts", "co2_cts", "n2_cts", "co_cts", "o3p_cts", "taustar11_cts", "hrkday_factor_cts", "nt_cts")]
    lines += [f"write({unit}) real({v},real64)" for v in vals]
    trailer = []
    if capture:
        trailer += ["write(audit_unit) real(hr110CTS(1:nl_cts_real),real64)",
                  "write(audit_unit) real(-q15umco2_gcm(iLon,iLat,:)/86400.,real64)",
                  "close(audit_unit)"]
    else:
        lines += ["flush(request_unit)", "read(reply_unit) hr110CTS(1:nl_cts_real)",
                  "read(reply_unit) RadCoolingRate(iLon,iLat,1:n_gcm,iBlock)"]
    def block(lines):
        return "".join("        "+line+"\n" for line in lines)
    if capture:
        body = body[:q] + block(lines) + body[q:j] + block(trailer) + body[j:]
    else:
        body = body[:i] + body[p:q] + block(lines) + body[j:]
    if not capture:
        tail = ("  RadCoolingRate(1:nLons,1:nLats,1:nAlts,iBlock) = &\n"
                "       -q15umco2_gcm(1:nLons,1:nLats,1:nAlts)/86400.")
        if body.count(tail) != 1:
            raise ValueError("pinned Mars NLTE exit changed")
        body = body.replace(tail, "")
    return source[:a] + body + source[b:]


def patch_nlte_populations(source, capture=False):
    a = source.index("subroutine NLTEdlvr11_CZALU(ierr,varerr)")
    b = source.index("end subroutine NLTEdlvr11_CZALU", a)
    body = source[a:b]
    uses = "  use iso_fortran_env, only: int32, real64\n"
    if not capture:
        uses += "  use JuliaColumnWire, only: begin_request, request_unit, reply_unit\n"
    body = body.replace("  implicit none", uses + "  implicit none\n  integer :: audit_unit, nb_peer", 1)
    i = body.index("  call unit  ( cax2, nl )")
    j = body.index("  if (input_cza.lt.1) then", i)
    unit = "audit_unit" if capture else "request_unit"
    lines = (["open(newunit=audit_unit,file='nlte_populations.bin',status='unknown',position='append',access='stream',form='unformatted')",
              "write(audit_unit) 16_int32"] if capture else ["call begin_request(16)"])
    lines += ["nb_peer=4", "if(input_cza.ge.1) nb_peer=5",
              f"write({unit}) int([nl,nb_peer,itt_cza],int32),real(tl(1),real64)",
              f"write({unit}) nu11,nu21,nu31,nu41", f"if(nb_peer==5) write({unit}) nu121"]
    indices = ("11", "21", "31", "41", "12")
    def send(operand, conditional=False):
        return ("if(nb_peer==5) " if conditional else "") + f"write({unit}) " + operand
    for names in (["a"+s for s in indices], ["e"+s for s in ("110","210","310","410","121")],
                  ["sl"+s for s in ("110","210","310","410","121")],
                  ["c"+s for s in ("110","210","310","410","121")]):
        for k, variable in enumerate(names):
            lines.append(send(variable, k == 4))
    for k, s1 in enumerate(indices):
        for l, s2 in enumerate(indices):
            if k != l:
                lines.append(send(f"(a{s1}{s2}(i,i),i=1,nl)", k == 4 or l == 4))
    outs = []
    if not capture:
        outs += ["flush(request_unit)"]
    for k, s in enumerate(indices):
        operation = f"write(audit_unit) el{s}" if capture else f"read(reply_unit) el{s}"
        outs.append(("if(nb_peer==5) " if k == 4 else "") + operation)
    if capture:
        outs += ["write(audit_unit) hr110,hr121", "close(audit_unit)"]
    else:
        outs += ["read(reply_unit) hr110,hr121"]
    def block(items):
        return "".join("  "+line+"\n" for line in items)
    body = body[:i] + block(lines) + (body[i:j] if capture else "") + block(outs) + body[j:]
    return source[:a] + body + source[b:]


def patch_nlte_coefficients(source, capture=False):
    a = source.index("subroutine NLTEdlvr11_CZALU(ierr,varerr)")
    b = source.index("end subroutine NLTEdlvr11_CZALU", a)
    body = source[a:b]
    uses = "  use iso_fortran_env, only: int32, real64\n"
    if not capture:
        uses += "  use JuliaColumnWire, only: begin_request, request_unit, reply_unit\n"
    body = body.replace("  implicit none", uses+"  implicit none\n  integer :: rate_unit, nb_rate",1)
    i = body.index("  tsurf = tl(1)")
    j = body.index("  call unit  ( cax2, nl )",i) if "  call unit  ( cax2, nl )" in body else body.index("  call begin_request(16)",i)
    k = body.index("  if (input_cza.lt.1) then",j)
    u = "rate_unit" if capture else "request_unit"
    codes = ("11","21","31","41","12")
    def packet(op):
        base = (["open(newunit=rate_unit,file='nlte_rates.bin',status='unknown',position='append',access='stream',form='unformatted')",
                 f"write(rate_unit) {op}_int32"] if capture else [f"call begin_request({op})"])
        return base+["nb_rate=4", "if(input_cza.ge.1) nb_rate=5",
                     f"write({u}) int([nl,nb_rate,itt_cza],int32)"]
    source_names = ["a"+v for v in codes]
    e = ("110","210","310","410","121")
    def io(op, names, hot_at=4):
        return [("if(nb_rate==5) " if index>=hot_at else "")+op+ " "+name for index,name in enumerate(names)]
    wr, reply = f"write({u})", "write(rate_unit)" if capture else "read(reply_unit)"
    trans = [("if(nb_rate==5) " if q==4 or r==4 else "") + reply+f" (a{v}{w}(i,i),i=1,nl)"
             for q,v in enumerate(codes) for r,w in enumerate(codes) if q!=r]
    e_names=["a21_einst","a31_einst","a41_einst","a12_einst"]
    step1 = packet(20) + [wr+" tl,co2,n2,co,o3p",
       "if(nb_rate==5) "+wr+" v626t1,v628t1,v636t1,v627t1"] + io(wr,["taustar21","taustar31","taustar41","taustar12"],3)
    step1 += io(wr,["vc"+v for v in e])
    out1 = ([] if capture else ["flush(request_unit)"]) + io(reply,source_names) + io(reply,["e"+v for v in e])
    out1 += io(reply,["sl"+v for v in e]) + io(reply,e_names,3) + trans + (["close(rate_unit)"] if capture else [])
    step2 = packet(21) + [wr+" co2", "if(nb_rate==5) "+wr+" v626t1"]
    step2 += io(wr,["el"+v for v in codes])+io(wr,["sl"+v for v in e])+io(wr,e_names,3)
    step2 += [wr+" hr110", wr+" real(hrkday_factor/ntl,real64)"]
    out2 = ([] if capture else ["flush(request_unit)"]) + [reply+" hr110,hr210,hr310,hr410,hr121",
              reply+" vt11,vt21,vt31,vt41"]
    if capture:
        out2 += ["close(rate_unit)"]
    else:
        out2 += ["if(nb_rate==4) then", "v626t1=vt11", "v628t1=vt21","v636t1=vt31", "v627t1=vt41","endif"]
    def block(lines):
        return "".join("  "+v+"\n" for v in lines)
    body = (body[:i]+block(step1)+(body[i:j] if capture else "")+block(out1)+body[j:k]+
            block(step2)+(body[k:] if capture else "")+block(out2))
    return source[:a]+body+source[b:]


def patch_nlte_optics(source, capture=False):
    routines = (("MZESC110",1,["taustar11_cts(1:nl_cts_real)"]),
                ("MZTUD110",2,["c110","vc110"]),
                ("MZESC121sub",3,["taustar","tauinf"]),
                ("MZTVC121sub",4,["vc"]))
    for name, mode, outputs in routines:
        a = source.index("subroutine "+name+" " if name != "MZTUD110" else "subroutine MZTUD110(")
        b = source.index("end subroutine "+name,a)
        body = source[a:b]
        uses = "  use iso_fortran_env, only: int32, real64\n"
        if not capture:
            uses += "  use JuliaColumnWire, only: begin_request, request_unit, reply_unit\n"
        body = body.replace("  implicit none",uses+"  implicit none\n  integer :: optics_unit",1)
        gethist = body.index("  call gethist_03")
        i = body.index("  call initial",gethist)
        u = "optics_unit" if capture else "request_unit"
        lines = (["open(newunit=optics_unit,file='nlte_optics.bin',status='unknown',position='append',access='stream',form='unformatted')",
                  "write(optics_unit) 22_int32"] if capture else ["call begin_request(22)"])
        if mode == 1:
            sizes = "nl_cts_real,nzy_cts_real"
            band = "1"
            vals = ["zl_cts(1:nl_cts_real)"]+[v+"(1:nzy_cts_real)" for v in ("zy_cts","py_cts","ty_cts","co2y_cts","nty_cts")]
        else:
            sizes = "nl,nzy"
            band = "ib"
            vals = ["zl","zy","py","ty","co2y","nty","v626t1"]
        lines += [f"write({u}) int([{mode},{sizes},nhist,nbox],int32)",
                  f"write({u}) int({band},int32),deltazdbl,deltanudbl,real(elow(1,2),real64),real(elow(1,{band}),real64)"]
        for v in vals+["thist(1:nhist)","no(1:nbox)","sk1(1:nhist,1:nbox)",
                       "xls1(1:nhist,1:nbox)","xld1(1:nhist,1:nbox)"]:
            lines += [f"write({u}) real({v},real64)"]
        if capture:
            lines += ["write(optics_unit) "+v for v in outputs]+["close(optics_unit)"]
        else:
            lines += ["flush(request_unit)"]+["read(reply_unit) "+v for v in outputs]
        if not capture:
            k = body.index("  do i=1,nzy")
            preserve_mixing = ("  mr_cts(1:nzy_cts_real)=co2y_cts(1:nzy_cts_real)/nty_cts(1:nzy_cts_real)\n"
                               if mode==1 else "  mr=co2y/nty\n")
            body = body[:k] + preserve_mixing + body[gethist:i]
        body += "".join("  "+v+"\n" for v in lines)
        source = source[:a]+body+source[b:]
    name = "interdp_ESCTVCISO"
    a = source.index("subroutine "+name+"\n")
    b = source.index("end subroutine "+name,a)
    body = source[a:b]
    body=body.replace("  implicit none",uses+"  implicit none\n  integer :: optics_unit",1)
    i=body.index("  do i=1,nl")
    lines=(["open(newunit=optics_unit,file='nlte_optics.bin',status='unknown',position='append',access='stream',form='unformatted')",
            "write(optics_unit) 22_int32"] if capture else ["call begin_request(22)"])
    lines += [f"write({u}) int([5,nl,nztabul,0,0],int32)",
              f"write({u}) real(pl,real64),lnpnbtab,tstar21tab,tstar31tab,tstar41tab,vc210tab,vc310tab,vc410tab"]
    lines += (["write(optics_unit) taustar21,taustar31,taustar41,vc210,vc310,vc410","close(optics_unit)"] if capture else
              ["flush(request_unit)","read(reply_unit) taustar21,taustar31,taustar41,vc210,vc310,vc410"])
    body=body[:len(body) if capture else i]+"".join("  "+v+"\n" for v in lines)
    source=source[:a]+body+source[b:]
    return source
