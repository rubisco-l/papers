function v=state_at_peaks(t,st)
% State bins are contiguous, half-open [start,end).
assert(all(abs(st.start_s(2:end)-st.end_s(1:end-1))<1e-8));i=discretize(t,[st.start_s;st.end_s(end)]);v=zeros(size(t));valid=~isnan(i)&t<st.end_s(end);v(valid)=st.buz_state(i(valid));
end
