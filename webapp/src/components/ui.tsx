import {
  createContext,
  useContext,
  useEffect,
  useId,
  useLayoutEffect,
  useRef,
  useState,
  type ButtonHTMLAttributes,
  type CSSProperties,
  type InputHTMLAttributes,
  type KeyboardEvent as ReactKeyboardEvent,
  type PointerEvent,
  type ReactNode,
  type RefObject,
} from 'react';
import { createPortal } from 'react-dom';
import { copyText, useFlash } from '../lib/files';
import type { Tone } from '../lib/labels';
import { Icon, type IconName } from './Icon';

export const cx = (...c: (string | false | null | undefined)[]) => c.filter(Boolean).join(' ');

/* --------------------------------------------------------------- tooltip */

/** Short hint on hover, focus or tap. Spread `props` on the element and render `bubble`. */
function useTip<T extends HTMLElement>(text: ReactNode) {
  const ref = useRef<T>(null);
  const bubble = useRef<HTMLDivElement>(null);
  const [open, setOpen] = useState(false);
  const id = useId();

  const place = () => {
    if (!ref.current || !bubble.current) return;
    const a = ref.current.getBoundingClientRect();
    const b = bubble.current;
    const x = Math.min(Math.max(8, a.left + a.width / 2 - b.offsetWidth / 2), window.innerWidth - b.offsetWidth - 8);
    const above = a.top - b.offsetHeight - 8;
    b.style.left = `${x}px`;
    b.style.top = `${above > 8 ? above : a.bottom + 8}px`;
  };
  useLayoutEffect(place, [open, text]);

  useEffect(() => {
    if (!open) return;
    // the Tab key scrolls the button into view, the hint moves along
    const scrolled = () => (ref.current?.matches(':focus-visible') ? place() : setOpen(false));
    const escape = (e: KeyboardEvent) => {
      if (e.key !== 'Escape') return;
      setOpen(false);
      // the first Escape closes the hint, the next one the panel behind it
      if (ref.current === document.activeElement) {
        e.preventDefault();
        e.stopPropagation();
      }
    };
    const outside = (e: Event) => !ref.current?.contains(e.target as Node) && setOpen(false);
    window.addEventListener('pointerdown', outside, true);
    window.addEventListener('scroll', scrolled, true);
    window.addEventListener('keydown', escape, true);
    return () => {
      window.removeEventListener('pointerdown', outside, true);
      window.removeEventListener('scroll', scrolled, true);
      window.removeEventListener('keydown', escape, true);
    };
  }, [open]);

  return {
    // a second tap or Enter gives no new focus
    show: () => setOpen(true),
    props: {
      ref,
      'aria-describedby': open ? id : undefined,
      onPointerEnter: (e: PointerEvent) => e.pointerType === 'mouse' && setOpen(true),
      onPointerLeave: () => setOpen(false),
      onFocus: () => setOpen(true),
      onBlur: () => setOpen(false),
    },
    bubble:
      open &&
      createPortal(
        <div ref={bubble} id={id} role="tooltip" className="tip-bubble">
          {text}
        </div>,
        // inside a modal dialog the hint must be part of the dialog to be visible
        ref.current?.closest('dialog') ?? document.body,
      ),
  };
}

/** `focusable`: also reachable by keyboard and touch */
export function Tip({ text, children, focusable }: { text: ReactNode; children: ReactNode; focusable?: boolean }) {
  const tip = useTip<HTMLSpanElement>(text);
  return (
    <span className="tip" tabIndex={focusable ? 0 : undefined} {...tip.props} onClick={focusable ? tip.show : undefined}>
      {children}
      {tip.bubble}
    </span>
  );
}

export function Help({ children }: { children: ReactNode }) {
  const tip = useTip<HTMLButtonElement>(children);
  return (
    <>
      <button type="button" className="help" aria-label="Help" {...tip.props} onClick={tip.show}>
        ?
      </button>
      {tip.bubble}
    </>
  );
}

/* --------------------------------------------------------------- buttons */

interface ButtonProps extends ButtonHTMLAttributes<HTMLButtonElement> {
  variant?: 'primary' | 'secondary' | 'ghost';
  icon?: IconName;
  busy?: boolean;
}

export function Button({ variant = 'secondary', icon, busy, children, className, onClick, ...rest }: ButtonProps) {
  return (
    // a busy button is not disabled, because it would lose the focus
    <button type="button" className={cx('btn', `btn-${variant}`, className)} aria-busy={busy} aria-disabled={busy || undefined} onClick={busy ? undefined : onClick} {...rest}>
      {busy ? <Spinner /> : icon && <Icon name={icon} size={16} />}
      {children}
    </button>
  );
}

/** Stops the job of a form. The button goes away, so the form (tabIndex -1) gets the focus. */
export const CancelButton = ({ onCancel }: { onCancel: () => void }) => (
  <Button
    onClick={(e) => {
      e.currentTarget.form?.focus({ preventScroll: true });
      onCancel();
    }}
  >
    Cancel
  </Button>
);

export function IconButton({ label, icon, size = 18, className, ...rest }: { label: string; icon: IconName; size?: number } & ButtonHTMLAttributes<HTMLButtonElement>) {
  return (
    <button type="button" className={cx('icon-btn', className)} aria-label={label} title={label} {...rest}>
      <Icon name={icon} size={size} />
    </button>
  );
}

/** One step in a list. At its end the button does nothing, but it is not disabled, because it would lose the focus. */
export const StepButton = ({ end, onClick, ...rest }: { label: string; icon: IconName; end: boolean; onClick: () => void }) => (
  <IconButton aria-disabled={end || undefined} onClick={end ? undefined : onClick} {...rest} />
);

/** Runs a job that ends in a saved file, and confirms it. */
export function SaveButton({ onSave, children, variant = 'secondary', icon = 'download', disabled }: {
  onSave: () => void | Promise<void>;
  children: ReactNode;
  variant?: ButtonProps['variant'];
  icon?: IconName;
  disabled?: boolean;
}) {
  const [busy, setBusy] = useState(false);
  const [saved, flash] = useFlash();
  return (
    <Button
      variant={variant}
      icon={saved ? 'check' : icon}
      busy={busy}
      disabled={disabled}
      onClick={async () => {
        setBusy(true);
        try {
          await onSave();
          flash();
        } finally {
          setBusy(false);
        }
      }}
    >
      {children}
      {saved && <span className="sr-only" role="status">Saved</span>}
    </Button>
  );
}

export function CopyButton({ text, label }: { text: string | (() => string); label: string }) {
  const [copied, flash] = useFlash();
  return (
    <button
      type="button"
      className={cx('icon-btn', 'icon-btn-sm', copied && 'is-done')}
      aria-label={copied ? 'Copied' : label}
      title={copied ? 'Copied' : label}
      onClick={async (e) => {
        e.stopPropagation();
        await copyText(typeof text === 'string' ? text : text());
        flash();
      }}
    >
      <Icon name={copied ? 'check' : 'copy'} size={15} />
    </button>
  );
}

/* ---------------------------------------------------------------- fields */

export function Field({ label, help, hint, error, children, className, group }: {
  label: string;
  help?: ReactNode;
  hint?: ReactNode;
  error?: string | null;
  children: ReactNode;
  className?: string;
  /** several controls under one label */
  group?: boolean;
}) {
  const id = useId();
  const Tag = group ? 'div' : 'label';
  return (
    <div className={cx('field', className)}>
      <span className="field-head">
        <Tag {...(group ? { id } : { htmlFor: id })} className="field-label">
          {label}
        </Tag>
        {help && <Help>{help}</Help>}
        {hint && <span className="field-hint">{hint}</span>}
      </span>
      <FieldId value={id}>{children}</FieldId>
      {error && (
        <span className="field-error" role="alert">
          {error}
        </span>
      )}
    </div>
  );
}

const FieldContext = createContext<string | undefined>(undefined);
const FieldId = ({ value, children }: { value: string; children: ReactNode }) => (
  <FieldContext.Provider value={value}>{children}</FieldContext.Provider>
);
export const useFieldId = () => useContext(FieldContext);

export function TextInput({ unit, invalid, className, ...rest }: { unit?: string; invalid?: boolean } & InputHTMLAttributes<HTMLInputElement>) {
  const id = useFieldId();
  return (
    <span className={cx('input', invalid && 'is-invalid', className)}>
      <input id={id} autoComplete="off" spellCheck={false} aria-invalid={invalid || undefined} {...rest} />
      {unit && <span className="input-unit">{unit}</span>}
    </span>
  );
}

export interface Option<T> {
  value: T;
  label: string;
  hint?: string;
  /** MultiSelect only: selecting this clears other items (e.g. "2 or more containers"). */
  exclusive?: boolean;
}

function listboxPosition(trigger: HTMLElement): CSSProperties {
  const rect = trigger.getBoundingClientRect();
  const vw = window.innerWidth;
  const vh = window.innerHeight;
  const minW = Math.min(Math.max(rect.width, 168), vw - 16);
  const maxW = Math.min(Math.max(rect.width + 88, 280), vw - 16);
  const below = vh - rect.bottom - 12;
  const above = rect.top - 12;
  const flip = below < 180 && above > below;
  const maxH = Math.min(300, Math.max(120, flip ? above : below));
  const left = Math.min(Math.max(8, rect.left), Math.max(8, vw - minW - 8));
  return flip
    ? { left, bottom: vh - rect.top + 6, minWidth: minW, maxWidth: maxW, maxHeight: maxH }
    : { left, top: rect.bottom + 6, minWidth: minW, maxWidth: maxW, maxHeight: maxH };
}

export function Select<T extends string | number>({ value, options, onChange, label, active, disabled }: {
  value: T;
  options: Option<T>[];
  onChange: (v: T) => void;
  /** for selects without a visible label */
  label?: string;
  /** highlight: a filter is on */
  active?: boolean;
  disabled?: boolean;
}) {
  const id = useFieldId();
  const listId = useId();
  const triggerRef = useRef<HTMLButtonElement>(null);
  const listRef = useRef<HTMLDivElement>(null);
  const typeBuf = useRef({ text: '', at: 0 });
  const [open, setOpen] = useState(false);
  const [cursor, setCursor] = useState(-1);
  const [pos, setPos] = useState<CSSProperties | null>(null);

  const selectedIndex = Math.max(0, options.findIndex((o) => o.value === value));
  const selected = options[selectedIndex];

  const openList = (initial?: number) => {
    if (disabled || !options.length) return;
    setCursor(initial ?? selectedIndex);
    setOpen(true);
  };

  const closeList = (restoreFocus = false) => {
    setOpen(false);
    if (restoreFocus) triggerRef.current?.focus({ preventScroll: true });
  };

  const choose = (i: number) => {
    const opt = options[i];
    if (opt) onChange(opt.value);
    closeList(true);
  };

  useLayoutEffect(() => {
    if (!open || !triggerRef.current) return;
    const place = () => {
      if (triggerRef.current) setPos(listboxPosition(triggerRef.current));
    };
    place();
    const onScroll = (e: Event) => {
      if (e.target instanceof Node && listRef.current?.contains(e.target)) return;
      setOpen(false);
    };
    window.addEventListener('resize', place);
    window.addEventListener('scroll', onScroll, true);
    return () => {
      window.removeEventListener('resize', place);
      window.removeEventListener('scroll', onScroll, true);
    };
  }, [open, options.length]);

  useEffect(() => {
    if (!open) return;
    const outside = (e: Event) => {
      const target = e.target as Node;
      if (triggerRef.current?.contains(target) || listRef.current?.contains(target)) return;
      setOpen(false);
    };
    const onEsc = (e: KeyboardEvent) => {
      if (e.key !== 'Escape') return;
      e.preventDefault();
      e.stopPropagation();
      closeList(true);
    };
    document.addEventListener('pointerdown', outside, true);
    window.addEventListener('keydown', onEsc, true);
    return () => {
      document.removeEventListener('pointerdown', outside, true);
      window.removeEventListener('keydown', onEsc, true);
    };
  }, [open]);

  useEffect(() => {
    if (!open || cursor < 0) return;
    const el = listRef.current?.querySelector<HTMLElement>(`[data-idx="${cursor}"]`);
    el?.scrollIntoView({ block: 'nearest' });
  }, [open, cursor]);

  const handleKeyDown = (e: ReactKeyboardEvent<HTMLButtonElement>) => {
    if (disabled || !options.length) return;
    if (!open) {
      if (e.key === 'ArrowDown' || e.key === 'ArrowUp' || e.key === 'Enter' || e.key === ' ') {
        e.preventDefault();
        openList(selectedIndex);
      }
      return;
    }
    if (e.key === 'ArrowDown') {
      e.preventDefault();
      setCursor((c) => (c + 1) % options.length);
    } else if (e.key === 'ArrowUp') {
      e.preventDefault();
      setCursor((c) => (c - 1 + options.length) % options.length);
    } else if (e.key === 'Home') {
      e.preventDefault();
      setCursor(0);
    } else if (e.key === 'End') {
      e.preventDefault();
      setCursor(options.length - 1);
    } else if (e.key === 'Enter' || e.key === ' ') {
      e.preventDefault();
      if (cursor >= 0) choose(cursor);
    } else if (e.key === 'Tab') {
      setOpen(false);
    } else if (e.key.length === 1 && !e.ctrlKey && !e.metaKey && !e.altKey) {
      const now = Date.now();
      const next = now - typeBuf.current.at < 600 ? typeBuf.current.text + e.key.toLowerCase() : e.key.toLowerCase();
      typeBuf.current = { text: next, at: now };
      const hit = options.findIndex((o) => o.label.toLowerCase().startsWith(next));
      if (hit >= 0) setCursor(hit);
    }
  };

  return (
    <>
      <button
        ref={triggerRef}
        id={id}
        type="button"
        role="combobox"
        aria-label={label}
        aria-haspopup="listbox"
        aria-expanded={open}
        aria-controls={open ? listId : undefined}
        aria-activedescendant={open && cursor >= 0 ? `${listId}-${cursor}` : undefined}
        disabled={disabled}
        className={cx('select', active && 'is-active', open && 'is-open')}
        onClick={() => (open ? closeList() : openList())}
        onKeyDown={handleKeyDown}
      >
        <span className="select-value">{selected?.label ?? ''}</span>
        <Icon name="down" size={15} className="select-caret" />
      </button>
      {open &&
        pos &&
        createPortal(
          <div ref={listRef} id={listId} role="listbox" aria-label={label} className="select-list" style={pos}>
            {options.map((o, i) => {
              const isSelected = o.value === value;
              return (
                <button
                  key={String(o.value)}
                  id={`${listId}-${i}`}
                  data-idx={i}
                  type="button"
                  role="option"
                  aria-selected={isSelected}
                  className={cx('select-opt', isSelected && 'is-selected', cursor === i && 'is-cursor')}
                  onPointerEnter={() => setCursor(i)}
                  onMouseDown={(e) => e.preventDefault()}
                  onClick={() => choose(i)}
                >
                  <span className="select-opt-text">
                    <span>{o.label}</span>
                    {o.hint && <small>{o.hint}</small>}
                  </span>
                  {isSelected && <Icon name="check" size={14} className="select-check" />}
                </button>
              );
            })}
          </div>,
          triggerRef.current?.closest('dialog') ?? document.body,
        )}
    </>
  );
}

/** Multi-select dropdown sharing Select's popover styling. Empty `values` means All. */
export function MultiSelect<T extends string | number>({ values, options, onChange, label, placeholder, disabled }: {
  values: T[];
  options: Option<T>[];
  onChange: (v: T[]) => void;
  label?: string;
  placeholder: string;
  disabled?: boolean;
}) {
  const id = useFieldId();
  const listId = useId();
  const triggerRef = useRef<HTMLButtonElement>(null);
  const listRef = useRef<HTMLDivElement>(null);
  const typeBuf = useRef({ text: '', at: 0 });
  const [open, setOpen] = useState(false);
  const [cursor, setCursor] = useState(0);
  const [pos, setPos] = useState<CSSProperties | null>(null);

  const selectedSet = new Set(values);
  const exclusiveSet = new Set(options.filter((o) => o.exclusive).map((o) => o.value));
  const selectedOptions = options.filter((o) => selectedSet.has(o.value));
  // index 0 is the "All" reset row, 1..options.length map to `options`
  const totalItems = options.length + 1;

  const openList = () => {
    if (disabled || !options.length) return;
    const firstSelected = options.findIndex((o) => selectedSet.has(o.value));
    setCursor(firstSelected >= 0 ? firstSelected + 1 : 0);
    setOpen(true);
  };

  const closeList = (restoreFocus = false) => {
    setOpen(false);
    if (restoreFocus) triggerRef.current?.focus({ preventScroll: true });
  };

  const activate = (idx: number) => {
    if (idx === 0) {
      if (values.length) onChange([]);
      closeList(true);
      return;
    }
    const opt = options[idx - 1];
    if (!opt) return;
    if (opt.exclusive) {
      onChange(selectedSet.has(opt.value) && values.length === 1 ? [] : [opt.value]);
      closeList(true);
      return;
    }
    const base = values.filter((v) => !exclusiveSet.has(v));
    const next = base.includes(opt.value) ? base.filter((v) => v !== opt.value) : [...base, opt.value];
    onChange(next);
  };

  useLayoutEffect(() => {
    if (!open || !triggerRef.current) return;
    const place = () => {
      if (triggerRef.current) setPos(listboxPosition(triggerRef.current));
    };
    place();
    const onScroll = (e: Event) => {
      if (e.target instanceof Node && listRef.current?.contains(e.target)) return;
      setOpen(false);
    };
    window.addEventListener('resize', place);
    window.addEventListener('scroll', onScroll, true);
    return () => {
      window.removeEventListener('resize', place);
      window.removeEventListener('scroll', onScroll, true);
    };
  }, [open, options.length]);

  useEffect(() => {
    if (!open) return;
    const outside = (e: Event) => {
      const target = e.target as Node;
      if (triggerRef.current?.contains(target) || listRef.current?.contains(target)) return;
      setOpen(false);
    };
    const onEsc = (e: KeyboardEvent) => {
      if (e.key !== 'Escape') return;
      e.preventDefault();
      e.stopPropagation();
      closeList(true);
    };
    document.addEventListener('pointerdown', outside, true);
    window.addEventListener('keydown', onEsc, true);
    return () => {
      document.removeEventListener('pointerdown', outside, true);
      window.removeEventListener('keydown', onEsc, true);
    };
  }, [open]);

  useEffect(() => {
    if (!open || cursor < 0) return;
    const el = listRef.current?.querySelector<HTMLElement>(`[data-idx="${cursor}"]`);
    el?.scrollIntoView({ block: 'nearest' });
  }, [open, cursor]);

  const handleKeyDown = (e: ReactKeyboardEvent<HTMLButtonElement>) => {
    if (disabled || !options.length) return;
    if (!open) {
      if (e.key === 'ArrowDown' || e.key === 'ArrowUp' || e.key === 'Enter' || e.key === ' ') {
        e.preventDefault();
        openList();
      }
      return;
    }
    if (e.key === 'ArrowDown') {
      e.preventDefault();
      setCursor((c) => (c + 1) % totalItems);
    } else if (e.key === 'ArrowUp') {
      e.preventDefault();
      setCursor((c) => (c - 1 + totalItems) % totalItems);
    } else if (e.key === 'Home') {
      e.preventDefault();
      setCursor(0);
    } else if (e.key === 'End') {
      e.preventDefault();
      setCursor(totalItems - 1);
    } else if (e.key === 'Enter' || e.key === ' ') {
      e.preventDefault();
      if (cursor >= 0) activate(cursor);
    } else if (e.key === 'Tab') {
      setOpen(false);
    } else if (e.key.length === 1 && !e.ctrlKey && !e.metaKey && !e.altKey) {
      const now = Date.now();
      const next = now - typeBuf.current.at < 600 ? typeBuf.current.text + e.key.toLowerCase() : e.key.toLowerCase();
      typeBuf.current = { text: next, at: now };
      const hit = options.findIndex((o) => o.label.toLowerCase().startsWith(next));
      if (hit >= 0) setCursor(hit + 1);
    }
  };

  const summary = selectedOptions.length === 0 ? placeholder : selectedOptions[0].label;
  const fullTitle = selectedOptions.length > 1 ? selectedOptions.map((o) => o.label).join(', ') : undefined;
  const firstExclusive = options.findIndex((o) => o.exclusive);

  return (
    <>
      <button
        ref={triggerRef}
        id={id}
        type="button"
        role="combobox"
        aria-label={label}
        aria-haspopup="listbox"
        aria-expanded={open}
        aria-controls={open ? listId : undefined}
        aria-activedescendant={open && cursor >= 0 ? `${listId}-${cursor}` : undefined}
        title={fullTitle}
        disabled={disabled}
        className={cx('select', selectedOptions.length > 0 && 'is-active', open && 'is-open')}
        onClick={() => (open ? closeList() : openList())}
        onKeyDown={handleKeyDown}
      >
        <span className="select-value">{summary}</span>
        {selectedOptions.length > 1 && <span className="select-count num">+{selectedOptions.length - 1}</span>}
        <Icon name="down" size={15} className="select-caret" />
      </button>
      {open &&
        pos &&
        createPortal(
          <div ref={listRef} id={listId} role="listbox" aria-label={label} aria-multiselectable="true" className="select-list" style={pos}>
            <button
              id={`${listId}-0`}
              data-idx={0}
              type="button"
              role="option"
              aria-selected={values.length === 0}
              className={cx('select-opt', values.length === 0 && 'is-selected', cursor === 0 && 'is-cursor')}
              onPointerEnter={() => setCursor(0)}
              onMouseDown={(e) => e.preventDefault()}
              onClick={() => activate(0)}
            >
              <span className="select-opt-text">
                <span>{placeholder}</span>
              </span>
              {values.length === 0 && <Icon name="check" size={14} className="select-check" />}
            </button>
            <div className="select-sep" role="presentation" />
            {options.map((o, i) => {
              const idx = i + 1;
              const isSelected = selectedSet.has(o.value);
              return (
                <div key={String(o.value)} className="select-item-wrap">
                  {i === firstExclusive && <div className="select-sep" role="presentation" />}
                  <button
                    id={`${listId}-${idx}`}
                    data-idx={idx}
                    type="button"
                    role="option"
                    aria-selected={isSelected}
                    className={cx('select-opt', isSelected && 'is-selected', cursor === idx && 'is-cursor')}
                    onPointerEnter={() => setCursor(idx)}
                    onMouseDown={(e) => e.preventDefault()}
                    onClick={() => activate(idx)}
                  >
                    {!o.exclusive && (
                      <span className={cx('select-box', isSelected && 'is-on')} aria-hidden="true">
                        {isSelected && <Icon name="check" size={11} />}
                      </span>
                    )}
                    <span className="select-opt-text">
                      <span>{o.label}</span>
                      {o.hint && <small>{o.hint}</small>}
                    </span>
                    {o.exclusive && isSelected && <Icon name="check" size={14} className="select-check" />}
                  </button>
                </div>
              );
            })}
          </div>,
          triggerRef.current?.closest('dialog') ?? document.body,
        )}
    </>
  );
}

/** A few exclusive choices side by side. */
export function Segmented<T extends string | number>({ value, options, onChange, label, block }: {
  value: T;
  options: (Option<T> & { icon?: IconName; disabled?: boolean })[];
  onChange: (v: T) => void;
  label?: string;
  block?: boolean;
}) {
  const labelledby = useFieldId();
  const name = useId();
  return (
    <div className={cx('segmented', block && 'is-block')} role="radiogroup" aria-label={label} aria-labelledby={label ? undefined : labelledby}>
      {options.map((o) => (
        <label key={String(o.value)} title={o.hint} className={cx(o.value === value && 'is-on')}>
          <input type="radio" name={name} checked={o.value === value} disabled={o.disabled} onChange={() => onChange(o.value)} />
          {o.icon ? <Icon name={o.icon} size={16} /> : null}
          <span className={o.icon ? 'sr-only' : undefined}>{o.label}</span>
        </label>
      ))}
    </div>
  );
}

export function Checkbox({ checked, onChange, children, disabled }: {
  checked: boolean;
  onChange: (v: boolean) => void;
  children: ReactNode;
  disabled?: boolean;
}) {
  return (
    <label className="checkbox">
      <input type="checkbox" checked={checked} disabled={disabled} onChange={(e) => onChange(e.target.checked)} />
      <span className="checkbox-box">
        <Icon name="check" size={13} />
      </span>
      {children}
    </label>
  );
}

/* --------------------------------------------------------------- display */

export const Badge = ({ children, className }: { children: ReactNode; className?: string }) => <span className={cx('badge', className)}>{children}</span>;

/** Name of a loaded file; long names are cut. */
export const FileBadge = ({ name }: { name: string }) => (
  <span className="badge file-badge" title={name}>
    <Icon name="file" size={13} />
    <span>{name}</span>
  </span>
);

export function Alert({ tone = 'plain', icon = 'info', children, action }: { tone?: Tone; icon?: IconName; children: ReactNode; action?: ReactNode }) {
  return (
    <div className={cx('alert', `tone-${tone}`)} role={tone === 'amber' ? 'alert' : 'status'}>
      <Icon name={icon} size={18} />
      <div className="alert-body">{children}</div>
      {action}
    </div>
  );
}

export const Spinner = ({ size = 16 }: { size?: number }) => (
  <span className="spinner" style={{ width: size, height: size }} aria-hidden="true" />
);

/** value 0..1; without value: running, length unknown */
export function ProgressBar({ value, label }: { value?: number; label: string }) {
  const known = value !== undefined;
  return (
    <div
      className={cx('progress', !known && 'is-unknown')}
      role="progressbar"
      aria-label={label}
      aria-valuemin={0}
      aria-valuemax={100}
      aria-valuenow={known ? Math.round(value * 100) : undefined}
    >
      <span style={known ? { transform: `scaleX(${Math.max(0.01, value)})` } : undefined} />
    </div>
  );
}

export function Empty({ icon, title, action }: { icon: IconName; title: string; action?: ReactNode }) {
  return (
    <div className="empty">
      <Icon name={icon} size={26} />
      <p>{title}</p>
      {action}
    </div>
  );
}

export function PageHeader({ icon, title, aside }: { icon: IconName; title: string; aside?: ReactNode }) {
  return (
    <header className="page-head">
      <span className="emblem">
        <Icon name={icon} size={22} />
      </span>
      <h1>{title}</h1>
      {aside && <div className="page-aside">{aside}</div>}
    </header>
  );
}

/* ------------------------------------------------------------- drop zone */

export function DropZone({ accept, multiple, onFiles, children, className, label, busy }: {
  accept: string;
  multiple?: boolean;
  onFiles: (files: File[]) => void;
  children: ReactNode;
  className?: string;
  label: string;
  busy?: boolean;
}) {
  const [over, setOver] = useState(false);
  const depth = useRef(0);
  return (
    <label
      className={cx('drop', over && 'is-over', busy && 'is-busy', className)}
      onDragEnter={(e) => {
        e.preventDefault();
        depth.current++;
        setOver(true);
      }}
      onDragOver={(e) => e.preventDefault()}
      onDragLeave={() => {
        if (--depth.current <= 0) setOver(false);
      }}
      onDrop={(e) => {
        e.preventDefault();
        depth.current = 0;
        setOver(false);
        const files = [...e.dataTransfer.files];
        if (files.length && !busy) onFiles(multiple ? files : files.slice(0, 1));
      }}
    >
      <input
        type="file"
        className="sr-only"
        aria-label={label}
        accept={accept}
        multiple={multiple}
        disabled={busy}
        onChange={(e) => {
          const files = [...(e.target.files ?? [])];
          e.target.value = ''; // choosing the same file again must work
          if (files.length) onFiles(files);
        }}
      />
      {children}
    </label>
  );
}

/* ------------------------------------------------------------------ menu */

export function Menu({ label, icon, items }: {
  label: string;
  icon?: IconName;
  items: { label: string; hint?: string; onSelect: () => void | Promise<void> }[];
}) {
  const ref = useRef<HTMLDivElement>(null);
  const [open, setOpen] = useState(false);
  const [busy, setBusy] = useState(false);
  const [done, flash] = useFlash();

  useEffect(() => {
    if (!open) return;
    const outside = (e: Event) => !ref.current?.contains(e.target as Node) && setOpen(false);
    document.addEventListener('pointerdown', outside);
    ref.current?.querySelector<HTMLButtonElement>('[role=menuitem]')?.focus({ preventScroll: true });
    ref.current?.querySelector('.menu-list')?.scrollIntoView({ block: 'nearest' });
    return () => document.removeEventListener('pointerdown', outside);
  }, [open]);

  const close = () => {
    setOpen(false);
    ref.current?.querySelector('button')?.focus();
  };

  const move = (step: number) => {
    const all = [...(ref.current?.querySelectorAll<HTMLButtonElement>('[role=menuitem]') ?? [])];
    const i = all.indexOf(document.activeElement as HTMLButtonElement);
    all[(i + step + all.length) % all.length]?.focus();
  };

  return (
    <div
      className="menu"
      ref={ref}
      onBlur={(e) => e.relatedTarget && !e.currentTarget.contains(e.relatedTarget as Node) && setOpen(false)}
      onKeyDown={(e) => {
        if (!open) return;
        if (e.key === 'Escape') {
          // keeps the entry panel open
          e.preventDefault();
          e.stopPropagation();
          close();
        } else if (e.key === 'ArrowDown' || e.key === 'ArrowUp') {
          e.preventDefault();
          move(e.key === 'ArrowDown' ? 1 : -1);
        }
      }}
    >
      <Button icon={done ? 'check' : icon} busy={busy} aria-haspopup="menu" aria-expanded={open} onClick={() => setOpen(!open)}>
        {label}
        <Icon name="down" size={15} className="menu-caret" />
      </Button>
      {open && (
        <div className="menu-list" role="menu">
          {items.map((i) => (
            <button
              key={i.label + (i.hint ?? '')}
              type="button"
              role="menuitem"
              onClick={async () => {
                close();
                setBusy(true);
                try {
                  await i.onSelect();
                  flash();
                } finally {
                  setBusy(false);
                }
              }}
            >
              {i.label}
              {i.hint && <span>{i.hint}</span>}
            </button>
          ))}
        </div>
      )}
    </div>
  );
}

/** Width of an element, kept up to date. */
export function useWidth<T extends HTMLElement>(): [RefObject<T | null>, number] {
  const ref = useRef<T>(null);
  const [width, setWidth] = useState(0);
  useLayoutEffect(() => {
    const el = ref.current;
    if (!el) return;
    setWidth(el.clientWidth);
    const o = new ResizeObserver(() => setWidth(el.clientWidth));
    o.observe(el);
    return () => o.disconnect();
  }, []);
  return [ref, width];
}
