/* The settings of registry/method/vocalwind.json, worked out, for what ships without the rest of the registry. Written by
`bash scripts/musebots.sh registry view` (native/registry src/view/browser.rs), never by hand. */
const VALUES={"settings":{
"faust-host":{"alignment":8,"defaultSampleRate":48000,"maxBlock":8192,"defaultBlock":512,"minimumPages":2,"pageBytes":65536,"offlinePages":4,"livePages":8},
"tract-spectra":{"contourBlock":64,"peak":0.5,"glottalRolloffPower":2,"rampSeconds":0.02,"harmonicCeiling":0.9},
"voice-analysis":{"nearDeepest":0.03,"yinThreshold":0.15,"f0MaxHz":1200,"f0MinHz":60,"f0HopSeconds":0.01,"f0WindowSeconds":0.04,"voicedWithinDb":30,"formantCount":4,"formantHopSeconds":0.01,"formantWindowSeconds":0.03,"harmonicSearch":0.25,"envelopePoints":512,"formantMaxBandwidthHz":600,"formantMinHz":150,"rootSweeps":500,"rootStartTurn":0.4,"rootStartRadius":0.9,"preEmphasis":0.97,"lpcOrder":12,"lpcRate":11025,"maxHz":8000,"hopSeconds":0.005,"windowSeconds":0.04,"powerFloor":1e-20},
"label-place":{"clear":1.5,"reach":24,"step":1.5},
"line-art":{"legendLine":24,"halfStep":0.5,"viewQuantile":0.02,"niceSteps":[1,2,5,10],"scaleTick":5,"nameReachCm":1.2,"nameRoomCm":{"behind":3.5,"before":2.2,"over":1.4},"nameOverPalateCm":0.7,"nameClearCm":0.4,"farBelowCm":100,"neckDownCm":3,"neckForwardCm":6,"neckStepCm":0.1,"neckTissueCm":1.4,"handleShare":0.3333333333333333,"straightOverCm":1.2,"cornerDegrees":40,"arrowHead":5,"flowSideGap":18,"flowHeader":16,"flowRowGap":30,"flowGap":22,"flowLine":12,"flowPad":6,"profileColumns":3,"panelLabelRoom":18,"panelGap":16,"timeTicks":6,"hzTickStep":1000,"dbTickStep":10,"spectrumTicksHz":[50,100,200,500,1000,2000,5000],"spectrumRangeDb":70,"spectrumMaxHz":5000,"spectrumMinHz":50,"spectrogramMaxHz":5000,"contourLevelsDb":[-20,-30,-40,-50,-60,-70],"trackStroke":1.25,"contourStroke":0.5,"precision":10,"axisLabelGap":30,"labelGap":4,"tickLength":4,"titleSize":12,"fontSize":10,"untitledTop":8,"margin":{"left":56,"right":16,"top":28,"bottom":40},"height":360,"width":720,"titleGaps":2,"markerTicks":2,"entryClearGaps":2,"a4":440},
"vocalwind-wasi":{"most":24,"room":4194304},
"yin-correlation":{"transform":{"least":2,"unasked":131072,"most":262144},"directBelowShare":1e-10}
}};
const own=(table,key)=>table&&Object.hasOwn(table,key)?table[key]:undefined;
const held=(at,found)=>{
  const moved=own(globalThis.MUSEBOTS_REGISTRY_PERTURB,at)??found;
  if(moved===undefined)throw new Error(`registry: there is no ${at}`);
  return moved;
};
export const setting=(method,name)=>held(`setting:${method}:${name}`,own(own(VALUES.settings,method),name));
export const frozenCopy=value=>value&&typeof value==='object'?Object.freeze(Array.isArray(value)?value.map(frozenCopy):Object.fromEntries(Object.entries(value).map(([key,inner])=>[key,frozenCopy(inner)]))):value;
export const settingsOf=method=>Object.freeze(Object.fromEntries(Object.keys(held(`method:${method}`,own(VALUES.settings,method))).map(name=>[name,frozenCopy(setting(method,name))])));
